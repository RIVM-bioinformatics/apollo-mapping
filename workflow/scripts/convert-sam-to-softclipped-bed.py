#!/usr/bin/env python3

import os
import io
import sys
from pathlib import Path
from typing import Tuple
import pandas as pd
import numpy as np
import subprocess
import argparse

def read_genome_dict_from_sambam_file(bam_file:Path) -> dict:
    """ """
    cmd = ["samtools", "view", "-H", bam_file]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    stdout, _ = p.communicate()

    genome_dict = {}
    for line in stdout.splitlines():
        if line.startswith("@SQ"):
            parts = line.split("\t")
            chrom = [p.replace("SN:", "") for p in parts if p.startswith("SN:")][0]
            length = [int(p.replace("LN:", "")) for p in parts if p.startswith("LN:")][0]
            genome_dict[chrom] = length

    return genome_dict

def naive_is_headered_sambam_file(parser:argparse.ArgumentParser,arg:str,extensions=['.bam','.sam']) -> Path:
    """ Naively test if the provided argument is a headered SAM/BAM file """
    cmd = f"samtools view -H {arg}"
    if not os.path.isfile(arg):
        parser.error(f"not a file: {arg}")
    elif not os.path.splitext(arg)[-1] in extensions:
        parser.error(f"not a SAM/BAM file: {arg}")
    elif subprocess.run(cmd, shell=True, capture_output=True, text=True).stderr:
        parser.error(f"not a (headered) SAM/BAM file: {arg}")
    elif not subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout:
        parser.error(f"not a headered SAM/BAM file: {arg}")
    return Path(arg)

def naive_is_headered_sam_file(parser:argparse.ArgumentParser,arg:str) -> Path:
    """ Naively test if the provided argument is a headered SAM file """
    return naive_is_headered_sambam_file(parser,arg,extensions=['.sam'])

def naive_is_headered_bam_file(parser:argparse.ArgumentParser,arg:str) -> Path:
    """ Naively test if the provided argument is a headered BAM file """
    return naive_is_headered_sambam_file(parser,arg,extensions=['.bam'])

def get_parser() -> argparse.ArgumentParser:
    """ """
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "sambam_file",
        type=lambda x: naive_is_headered_sambam_file(parser, x),
        metavar="SAM/BAM",
        help="(unsorted) headered SAM/BAM file",
    )
    return parser

def sam2softclippedbed(sambam:Path, allow_dual_side_clipped:bool=False) -> pd.DataFrame:
    """Convert soft-clipped alignments to projected BED intervals.

    Args:
        sambam: Headered SAM or BAM file.
        allow_dual_side_clipped: Include reads clipped on both sides when true.

    Returns:
        A dataframe of projected intervals, including original coordinates.

    Raises:
        RuntimeError: If conversion fails without producing output.
    """
    genome_size_dict = read_genome_dict_from_sambam_file(sambam)

    cmd = """ samtools view -e 'cigar =~ "S" && cigar !~ "H"' -h %s | samtools view -Sbh | bedtools bamtobed -i - -cigar """ % sambam
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    outs, errs = p.communicate()
    PRE_FINAL_COLORDER: list[str] = ['chrom','sta','end','name','score','strand','cigar']
    FINAL_COLORDER: list[str] = PRE_FINAL_COLORDER + ['orig']
    if not outs:
        if p.returncode or errs:
            raise RuntimeError(f"Failed to convert {sambam}: {errs.decode(errors='replace')}")
        return pd.DataFrame(columns=FINAL_COLORDER)
    del(errs)
    df = pd.read_csv(io.BytesIO(outs), sep='\t', header=None)
    df.columns = PRE_FINAL_COLORDER
    # clipL aka clipLeft aka clipLeading: in both strands respresenting clipping upstream of the alignment start
    # clipR aka clipRight aka clipTrailing: in both strands respresenting clipping downstream of the alignment end
    df['clipL'] = df['cigar'].str.extract(r'^(\d+)S').astype(float)
    df['clipR'] = df['cigar'].str.extract(r'(\d+)S$').astype(float)
    if not allow_dual_side_clipped:
        df = df[df.clipL.isna() | df.clipR.isna()].copy()
        if df.empty:
            return pd.DataFrame(columns=FINAL_COLORDER)

    def get_clipped_coords(row:pd.Series) -> Tuple[int,int]:
        """ convert clipping lengths to the *projected*  coordinate sta,end ranges of the clipped area """
        if pd.isna(row['clipL']) == True:
            # only right-clipped; projection is downstream of the end coordinate
            return ( int(row['end']), int(row['end'])+int(row['clipR']) )
        elif pd.isna(row['clipR']) == True:
            # only left-clipped; projection is upstream of the start coordinate
            return ( int(row['sta'])-int(row['clipL']), int(row['sta']) )
        else:
            # Dual-sided rows are either removed or split before this helper runs.
            return (0,0)  # pragma: no cover

    # append original coordinates as concatenated string (track-and-trace input to output)
    df['orig'] = df['sta'].astype(str) + ',' + df['end'].astype(str)
    # now deal with dual-side clippings. These will yield original rows to get duplicated!
    extL = df[ ~df.clipL.isna() & ~df.clipR.isna() ].copy()
    extR = extL.copy()
    df = df[ df.clipL.isna() | df.clipR.isna() ]
    extL.clipR = pd.NA
    extR.clipL = pd.NA
    for _df in (df, extL, extR):
        if not _df.empty:
            _df[['clip_sta', 'clip_end']] = _df.apply(get_clipped_coords, axis=1, result_type='expand')

    # finalize: concat, set 0<=..<=end coordinates, sort and make BED6+cigar+orig
    df = pd.concat([df,extL,extR])
    df['clip_sta'] = df['clip_sta'].clip(lower=0)
    df['clip_end'] = np.minimum(df['clip_end'], df['chrom'].map(genome_size_dict))
    # remove entries with 0,0 or end,end coordinates (clipping at the very exterior of the sequences)
    df = df[df.clip_sta != df.clip_end]
    df.sort_values(by=['chrom','clip_sta','clip_end'],ascending=[True,True,False], inplace=True)

    # refactor to final dataframe
    df.drop(columns=['sta','end','clipL','clipR'], inplace=True)
    df.rename(columns=dict(clip_sta='sta',clip_end='end'),inplace=True)
    df = df[FINAL_COLORDER]
    df.reset_index(drop=True, inplace=True)

    #print(df.head(50))
    return df

if __name__ == "__main__":
    args = get_parser().parse_args()
    df = sam2softclippedbed(args.sambam_file)
    df.to_csv(sys.stdout,index=False,header=False,sep='\t')


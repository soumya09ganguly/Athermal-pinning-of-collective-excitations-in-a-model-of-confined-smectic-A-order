#!/usr/bin/env python3
"""Benchmark complete independent CPU jobs before selecting campaign workers."""
import argparse
from pathlib import Path
from stage03_compute import parallel_benchmark


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--executable',type=Path,required=True)
    args=p.parse_args()
    result=parallel_benchmark(args.out,args.executable)
    for r in result['records']:print(r,flush=True)
    print('Selected workers:',result['selected_workers'],flush=True)


if __name__=='__main__':main()

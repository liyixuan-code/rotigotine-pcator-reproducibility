#!/usr/bin/env python3
"""Standardize solvent-specific Gaussian files using an explicit source mapping.

The script copies GJF/LOG files to conf_1-conf_30 names, rewrites checkpoint
paths in copied GJF files, and records checksums. Original archives remain
unchanged under archive/source.
"""
from __future__ import annotations
import argparse, hashlib, re, shutil, zipfile
from pathlib import Path
import pandas as pd


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument('--source-dir', type=Path, required=True, help='Extracted source directory.')
    p.add_argument('--mapping', type=Path, required=True, help='CSV containing new_index and source_stem.')
    p.add_argument('--output-dir', type=Path, required=True)
    args = p.parse_args()
    mapping = pd.read_csv(args.mapping, encoding='utf-8-sig')
    inp = args.output_dir / 'inputs'; out = args.output_dir / 'outputs'
    inp.mkdir(parents=True, exist_ok=True); out.mkdir(parents=True, exist_ok=True)
    rows=[]
    for r in mapping.itertuples(index=False):
        idx=int(r.new_index); stem=str(r.source_stem); conf=f'conf_{idx}'
        gjf_matches=list(args.source_dir.rglob(stem+'.gjf')); log_matches=list(args.source_dir.rglob(stem+'.log'))
        if len(gjf_matches)!=1 or len(log_matches)!=1:
            raise RuntimeError(f'Expected one GJF and one LOG for {stem}; found {len(gjf_matches)} and {len(log_matches)}')
        text=gjf_matches[0].read_text(encoding='utf-8', errors='replace')
        text=re.sub(r'^\s*%chk\s*=.*$', f'%chk={conf}.chk', text, flags=re.I|re.M)
        (inp/(conf+'.gjf')).write_text(text, encoding='utf-8')
        shutil.copy2(log_matches[0], out/(conf+'.log'))
        rows.append({'conf_index':idx,'source_stem':stem,'gjf_sha256':sha256(inp/(conf+'.gjf')),'log_sha256':sha256(out/(conf+'.log'))})
    pd.DataFrame(rows).to_csv(args.output_dir/'metadata'/'standardization_manifest.csv', index=False)

if __name__ == '__main__':
    main()

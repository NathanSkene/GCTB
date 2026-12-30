"""Recompute scalar count diagnostics directly from retained synthetic draws."""
import argparse
import math
import os
from pathlib import Path
from statistics import mean, pstdev, pvariance
import subprocess
import tempfile

from seeded_gwfm import panel


def fit(binary, root, method, folder, text):
    dest = root / folder
    dest.mkdir()
    cmd = [str(binary.resolve()), '--' + method, 'RC', '--ldm-eigen', '.',
           '--gwas-summary', 'scan.ma', '--annot', 'mark.annot',
           '--seed', '47', '--thread', '1', '--ldm-eigen-cutoff', '0.995',
           '--chain-length', '150', '--burn-in', '56', '--thin', '10',
           '--out', folder + '/result', '--write-mcmc-bin']
    if text:
        cmd.append('--write-mcmc-txt')
    result = subprocess.run(cmd, cwd=root, env=dict(os.environ, OMP_NUM_THREADS='1'),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode or 'Analysis finished:' not in result.stdout:
        raise RuntimeError(result.stdout[-1500:])
    return dest


def check_counts(dest, chains):
    path = dest / 'result.mcmcsamples/CoreParameters.mcmcsamples.txt'
    header, *rows = path.read_text().splitlines()
    fields = header.split()
    values = [list(map(float, row.split())) for row in rows]
    assert len(values) == 10  # retained iterations 60, 70, ..., 150
    assert all(len(row) == chains * len(fields) for row in values)
    table = (dest / 'result.parRes').read_text().splitlines()
    summaries = {k: list(map(float, v)) for k, *v in (s.split() for s in table[1:])}
    labels = [k for k in fields if k.startswith('NumSnp')]
    assert len(labels) >= 2
    for row in values:
        for chain in range(chains):
            assert sum(row[chain * len(fields) + fields.index(k)] for k in labels) == 4096
    for label in labels:
        idx = fields.index(label)
        samples = [row[idx::len(fields)] for row in values]
        # GCTB reports SD across per-iteration averages for joint chains.
        averaged = list(map(mean, samples))
        reported = summaries[label]
        assert abs(reported[0] - mean(averaged)) < 1e-6, label
        assert abs(reported[1] - pstdev(averaged)) < 1e-6, label
        if chains > 1:
            by_chain = list(zip(*samples))
            within = mean(map(pvariance, by_chain))
            between = pvariance(map(mean, by_chain))
            if within:
                rhat = math.sqrt((len(samples) - 1) / len(samples) + between / within)
            else:
                rhat = math.inf if between else 1.0
            assert math.isclose(reported[2], rhat, abs_tol=0.00006), label


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('binary', type=Path)
    parser.add_argument('--reference', type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        panel(root)
        for method, n in [('sbayes', 1), ('gwfm', 4)]:
            current = fit(args.binary, root, method, method, True)
            check_counts(current, n)
            print(method, 'scalar summaries match retained draws')
            if args.reference:
                previous = fit(args.reference, root, method, method + '-prior', False)
                paths = ['result.snpRes', 'result.mcmcsamples/SnpEffects.mcmcsamples.bin']
                if method == 'gwfm':
                    paths.extend('result.' + suffix for suffix in ('lcs', 'gcs', 'lcsRes', 'gcsRes'))
                for path in paths:
                    data = (current / path).read_bytes()
                    assert data and data == (previous / path).read_bytes(), path
                print(method, len(paths), 'files identical to reference')

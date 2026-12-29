"""Run independent processes on synthetic high-LD pairs with a fixed seed."""
import argparse
from math import erfc, isfinite, sqrt
import os
from pathlib import Path
import random
import struct
import subprocess
import tempfile


def panel(root, blocks=16, pairs=128):
    # Orthonormal +/- eigenvectors for independent pairs with r=.98.
    rng = random.Random(731)
    width = 2 * pairs
    q = 1 / sqrt(2)
    with (root/'snp.info').open('w') as sites, (root/'ldm.info').open('w') as ld, \
            (root/'rsq0.5.pwld').open('w') as tags, (root/'scan.ma').open('w') as scan, \
            (root/'mark.annot').open('w') as mark:
        print('Chrom ID Index GenPos PhysPos A1 A2 A1Freq N Block', file=sites)
        print('Block Chrom StartSnpIdx StartSnpID EndSnpIdx EndSnpID NumSnps', file=ld)
        print('SNP1 SNP2 LDcorrelation', file=tags)
        print('SNP A1 A2 freq b se p N', file=scan)
        print('SNP Intercept mark', file=mark)
        for block in range(blocks):
            start = block * width
            end = start + width - 1
            chrom = block + 1
            print(block+1, chrom, start, f'v{start}', end, f'v{end}', width, file=ld)
            with (root/f'block{block+1}.eigen.bin').open('wb') as f:
                f.write(struct.pack('<iiff', width, width, width, 1.))
                f.write(struct.pack(f'<{width}f', *([1.98]*pairs + [.02]*pairs)))
                for right in (q, -q):
                    for j in range(pairs):
                        row = [0.] * width
                        row[2*j:2*j+2] = q, right
                        f.write(struct.pack(f'<{width}f', *row))
            for j in range(pairs):
                index = start + 2*j
                print(f'v{index+1} v{index} 0.98', file=tags)
                z = rng.gauss(0., 1.) + (9. if j == block else 0.)
                for k, value in enumerate((z, .98*z + sqrt(1-.98**2)*rng.gauss(0., 1.))):
                    snp = f'v{index+k}'
                    print(chrom, snp, 2*j+k, 0, 10000+500*(2*j+k), 'A C .3 100000',
                          block+1, file=sites)
                    se = 1 / sqrt(.42*(100000 + value**2))
                    print(snp, 'A C .3', value*se, se, erfc(abs(value)/sqrt(2)), 100000, file=scan)
                    print(snp, 1, rng.randrange(2), file=mark)


def run(binary, root, index, seed):
    dest = root / str(index)
    dest.mkdir()
    cmd = [str(binary), '--gwfm', 'RC', '--ldm-eigen', '.', '--gwas-summary', 'scan.ma',
           '--seed', str(seed), '--thread', '1', '--out', f'{index}/result', '--annot',
           'mark.annot', '--ldm-eigen-cutoff', '0.995', '--chain-length', '150', '--burn-in', '50']
    out = subprocess.run(cmd, env=dict(os.environ, OMP_NUM_THREADS='1'), cwd=root,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if out.returncode or 'MCMC cycles completed' not in out.stdout:
        raise RuntimeError(out.stdout[-1500:])
    files = {p.relative_to(dest).as_posix(): p.read_bytes() for p in dest.rglob('*') if p.is_file()}
    for key in ('result.snpRes', 'result.parRes', 'result.mcmcsamples/SnpEffects.mcmcsamples.bin'):
        assert files[key], key
    assert len(files['result.snpRes'].splitlines()) == 4097
    raw = files['result.mcmcsamples/SnpEffects.mcmcsamples.bin']
    rows, cols, _ = struct.unpack_from('=III', raw)
    assert (rows, cols) == (40, 4096)
    last = (-1, -1)
    seen = set()
    for row, col, value in struct.iter_unpack('=IIf', raw[12:]):
        assert row < rows and col < cols and isfinite(value)
        assert last < (row, col), 'duplicate or stale sample'
        last = row, col
        seen.add(row)
    assert len(seen) == rows  # strong synthetic signals in every chain
    return files


def check_replay(binary, root, expected):
    cmd = [str(binary), '--cs', '--mcmc-samples', '0/result', '--ldm-eigen', '.',
           '--thread', '1', '--out', 'replay']
    subprocess.run(cmd, cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=True)
    for suffix in ('lcs', 'lcsRes', 'gcs', 'gcsRes'):
        assert (root/f'replay.{suffix}').read_bytes() == expected[f'result.{suffix}']
    path = root/'0/result.mcmcsamples/SnpEffects.mcmcsamples.bin'
    original = path.read_bytes()
    for payload, diagnostic in (
            (original[:10], 'Invalid MCMC header'),
            (original[:-1], 'Truncated MCMC record'),
            (original+b'!', 'Truncated MCMC record'),
            (original+struct.pack('=IIf', 40, 0, 1.), 'Invalid MCMC coordinate'),
            (original+struct.pack('=IIf', 0, 4096, 1.), 'Invalid MCMC coordinate'),
            (original+struct.pack('=IIf', 0, 0, float('nan')), 'Invalid MCMC coordinate'),
            (original+original[-12:], 'Duplicate MCMC coordinate')):
        path.write_bytes(payload)
        out = subprocess.run(cmd, cwd=root, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, text=True)
        assert diagnostic in out.stdout, out.stdout[-500:]


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('binary', type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as d:
        root = Path(d)
        panel(root)
        first = run(args.binary.resolve(), root, 0, 47)
        for index in (1, 2):
            repeat = run(args.binary.resolve(), root, index, 47)
            assert repeat.keys() == first.keys()
            for key in first:
                assert first[key] == repeat[key], key
        other = run(args.binary.resolve(), root, 3, 83)
        assert first['result.snpRes'] != other['result.snpRes']
        check_replay(args.binary.resolve(), root, first)
        print(f'{len(first)} files matched across three processes. Changing seed changed the sample.')

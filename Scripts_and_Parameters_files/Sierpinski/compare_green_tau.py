"""Compare ALF legacy Sierpinski Green_tau diagonal and Green_localtau bin bytes."""
from pathlib import Path
import sys


def compare(full_dir, local_dir):
    bins = values = mismatches = 0
    worst = 0.
    with (Path(full_dir) / 'Green_tau').open('rb') as full, \
         (Path(local_dir) / 'Green_localtau').open('rb') as local:
        while header := full.readline():
            if header != local.readline():
                raise ValueError(f'Bin {bins + 1} header mismatch')
            n, cells, nt = map(int, header.split()[1:4])
            if cells != 1:
                raise ValueError('Expected a single unit cell')
            for _ in range(n):
                full.readline()  # Background field only in the full format
            full.readline()  # Momentum of the single cell
            local.readline()  # Position of the single cell
            for _ in range(nt):
                # Each complex record has two E25.17E3 fields and a newline.
                block = full.read(n*n*54)
                if len(block) != n*n*54 or block[-1:] != b'\n':
                    raise ValueError('Truncated or unexpected Green_tau format')
                for i in range(n):
                    offset = i*(n+1)*54
                    a = block[offset:offset+54]
                    b = local.readline()
                    if a != b:
                        mismatches += 1
                        worst = max(worst, abs(parse(a)-parse(b)))
                    values += 1
            bins += 1
        if not bins or local.read(1):
            raise ValueError('Empty reference or extra local data')
    return bins, values, mismatches, worst


def parse(record):
    return complex(*map(float, record.strip()[1:-1].split(b',')))


if __name__ == '__main__':
    result = compare(*sys.argv[1:])
    print('bins=%d values=%d differing=%d max_abs_error=%.6g' % result)
    sys.exit(int(result[2] != 0))

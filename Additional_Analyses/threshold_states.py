import argparse
import csv
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'

from sand_design import mesh_cases, solve

HERE = Path(__file__).resolve().parent
PATHS = ('S2_G3_H2_D1', 'S3_G2_H2_D1')
LOADS = (.47, .48, .484, .485, .486, .487, .488, .489, .49, .495, .50, .505, .51, .52, .53)


def cases():
    paths = {r['path_id']: r for r in mesh_cases(HERE.parent / 'Computation')}
    for n, levels, tolerance, loads in (
        (40, 10, 1e-7, LOADS), (80, 10, 1e-7, LOADS),
        (40, 40, 1e-8, (.5,)), (80, 40, 1e-8, (.5,)),
        (160, 10, 1e-7, LOADS)
    ):
        for fraction in loads:
            for path in PATHS:
                row = paths[path]
                assert float(row['load_fraction']) == .5
                yield (dict(row, H_N=float(row['H_N']) * fraction / .5,
                            load_fraction=fraction), n, levels, tolerance)


def responses(args):
    row, n, levels, tolerance = args
    head, gauss, element, residual = solve(row, n, levels - 1, tolerance)
    result = dict(row, elements=n, levels=levels, tolerance=tolerance,
                  max_final_residual=residual)
    for name, series in [('head', head), ('gauss', gauss), ('element', element)]:
        result.update({f'{name}_{i:02d}': x for i, x in enumerate(series)})
    return result


def main(workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        with (HERE / 'threshold_states.csv').open('w', encoding='utf-8', newline='') as f:
            for i, row in enumerate(pool.map(responses, cases())):
                if not i:
                    writer = csv.DictWriter(f, fieldnames=list(row))
                    writer.writeheader()
                writer.writerow(row)
                f.flush()


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--workers', type=int, default=2, choices=range(1, 5))
    main(parser.parse_args().workers)


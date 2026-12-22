import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
from threshold_states import responses
from sand_design import solve

HERE = Path(__file__).resolve().parent


def load_paths():
    D = 8.5
    for group, (geom, density) in enumerate(product(((3.7, 8.0), (4.6, 10.0)), (.60, .80)), start=1):
        nominal = dict(D0_m=D, D_actual_m=D, L_m=D*geom[0], h_m=D*geom[1],
                       H_N=0, Dr=density, wall=.016*D, path_id=f'G{group}')
        reference = solve(nominal, ne=40, levels=39, tol=1e-8, control=True)
        for delta, suffix in ((-.05, 'minus'), (.05, 'plus')):
            for index in range(12, 33):
                ratio = index/40
                inputs = dict(nominal, D_actual_m=D*(1+delta), H_N=ratio*reference,
                              H_ref_N=reference, load_fraction=ratio, diameter_step=delta,
                              path_id=f'P{group}_{suffix}_{index:02d}')
                yield inputs, 40, 40, 1e-8


def main(workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        with (HERE/'diameter_states.csv').open('w', encoding='utf-8', newline='') as f:
            for i, row in enumerate(pool.map(responses, load_paths())):
                if i == 0:
                    writer = csv.DictWriter(f, fieldnames=list(row))
                    writer.writeheader()
                writer.writerow(row)
                f.flush()


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--workers', type=int, default=2, choices=range(1, 5))
    main(parser.parse_args().workers)


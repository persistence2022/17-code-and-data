import csv
from itertools import groupby, permutations
from math import fsum, isclose
from pathlib import Path
from statistics import median


folder = Path(__file__).resolve().parent
computation = folder.parent / 'Computation'
channels = ('p', 'm', 'Hb', 'Mb')


def records(path):
    with path.open(encoding='utf-8-sig', newline='') as file:
        yield from csv.DictReader(file)


def write(path, rows):
    with path.open('w', encoding='utf-8', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def responses():
    vertices = computation / 'results/mechanism/formal/vertex_responses.csv'
    metadata = {r['path_id']: r for r in records(vertices) if r['soil_id'] != '1'}
    for study, path in (
        ('primary', computation / 'Coupling/sand_extension.csv'),
        ('factorial', folder / 'factorial.csv'),
        ('mesh', folder / 'mesh.csv')
    ):
        for r in records(path):
            key = r['path_id']
            if study == 'primary':
                meta = metadata[key]
                density = {'2': 0.55, '3': 0.85}[meta['soil_id']]
                elements = 40
                step = float(meta['diameter_step'])
                columns = ('u_mask', 'M_mask')
            else:
                meta = r
                density = float(r['Dr'])
                elements = int(r['elements'])
                step = round(float(r['D_actual_m']) / float(r['D0_m']) - 1, 10)
                columns = ('head_', 'gauss_', 'element_')
            for label, prefix in zip(('displacement', 'sampled_peak', 'element_peak'), columns):
                identifiers = dict(
                    study=study, elements=elements, path_id=key, output=label,
                    unit='m' if label == 'displacement' else 'N m',
                    load_fraction=float(meta['load_fraction']),
                    relative_density=density, diameter_step=step
                )
                yield identifiers, [float(r[f'{prefix}{j:02d}']) for j in range(32)]


def marginal_means(response, blocks):
    increments = [[] for _ in blocks]
    for order in permutations(range(len(blocks))):
        start = 0
        for j in order:
            end = start | blocks[j]
            increments[j].append(response[end] - response[start])
            start = end
    return [fsum(values) / len(values) for values in increments]


def contrasts(response):
    terms = list(response)
    for bit in (1, 2, 4, 8, 16):
        for mask in range(32):
            if mask & bit:
                terms[mask] -= terms[mask ^ bit]
    return terms


def difference_terms(terms):
    contributions = []
    for mask in range(16, 32):
        n = (mask & 3).bit_count()
        b = (mask & 12).bit_count()
        contributions.append((2 - n) * terms[mask] / (1 + b))
    return contributions[0], fsum(contributions[1:])


def leader(phi):
    return channels[max(range(4), key=lambda i: abs(phi[i]))]


def analyse(info, response):
    a = marginal_means(response, (1, 18, 4, 8))
    b = marginal_means(response, (17, 2, 4, 8))
    da, db = a[0] - a[1], b[0] - b[1]
    sa, sb = a[0] + a[1], b[0] + b[1]
    direct, interaction = difference_terms(contrasts(response))
    effects = [response[i + 16] - response[i] for i in range(16)]
    conditional = fsum(
        (effects[base + 1] + effects[base + 2]) * weight
        for base, weight in ((0, 1 / 3), (4, 1 / 6), (8, 1 / 6), (12, 1 / 3))
    )
    magnitude = fsum(map(abs, a))
    shift = db - da
    assert isclose(direct + interaction, shift, rel_tol=1e-11, abs_tol=1e-12 * magnitude)
    assert isclose(conditional, shift, rel_tol=1e-11, abs_tol=1e-12 * magnitude)
    assert sa * sb > 0 and da != 0 and db != 0 and shift != 0
    assert leader(a) in ('p', 'm') and leader(b) in ('p', 'm')
    psi = shift / (-da)
    simple = direct / (-da)
    switch = int(leader(a) != leader(b))
    assert switch == int(psi > 1)
    return dict(
        **info,
        phi_p_A=a[0], phi_m_A=a[1], phi_p_B=b[0], phi_m_B=b[1],
        leader_A=leader(a), leader_B=leader(b),
        d_A=da, d_B=db, s_A=sa, s_B=sb, sum_abs_A=magnitude,
        delta_d=shift, delta_s=sb - sa, abs_delta_s_over_delta_d_pct=100 * abs((sb - sa) / shift),
        twice_singleton=direct, interaction=interaction,
        c_effect_min=min(effects), c_effect_max=max(effects),
        delta_p=b[0] - a[0], delta_m=b[1] - a[1],
        psi=psi, psi_singleton=simple, switch=switch,
        switch_singleton=int(simple > 1),
        abs_d_A_pct=100 * abs(da) / magnitude,
        abs_delta_d_pct=100 * abs(shift) / magnitude,
        abs_interaction_pct=100 * abs(interaction / shift)
    )


def summaries(data):
    def group_key(row):
        return row['study'], row['output'], row['load_fraction']

    for (study, output, load), group in groupby(sorted(data, key=group_key), key=group_key):
        rows = list(group)
        psi = [r['psi'] for r in rows]
        yield dict(
            study=study, elements=rows[0]['elements'], output=output,
            load_fraction=load, cases=len(rows),
            switches=sum(r['switch'] for r in rows),
            switches_singleton=sum(r['switch_singleton'] for r in rows),
            psi_min=min(psi), psi_median=median(psi), psi_max=max(psi),
            median_abs_d_A_pct=median(r['abs_d_A_pct'] for r in rows),
            median_abs_delta_d_pct=median(r['abs_delta_d_pct'] for r in rows),
            median_abs_interaction_pct=median(r['abs_interaction_pct'] for r in rows),
            max_abs_delta_s_over_delta_d_pct=max(r['abs_delta_s_over_delta_d_pct'] for r in rows),
            max_abs_interaction_pct=max(r['abs_interaction_pct'] for r in rows)
        )


if __name__ == '__main__':
    data = [analyse(info, x) for info, x in responses()]
    write(folder / 'coupling_shift.csv', data)
    write(folder / 'coupling_shift_summary.csv', list(summaries(data)))

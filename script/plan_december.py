"""Physical configurations for plan_20261203; no simulation is launched here.

The plotting clock uses initial total object count and total mass, as in
Yiming's report. The physical scale is r_vir=2 pc and m_single=1 Msun.
Trace components are excluded from physical particle counts.
"""
import math

G_PC3_MSUN_GYR2 = 4.498502151575286e3
VIRIAL_RADIUS_PC = 2.0
MODELS = ('none', 'primordial', 'threebody', 'both')


def physical_units(single_number, binary_fraction, dm_ratio):
    nb = single_number * binary_fraction / (1 - binary_fraction)
    nd = dm_ratio * single_number / .1
    mass = single_number + 2 * nb + .1 * nd
    number = single_number + nb + nd
    a = VIRIAL_RADIUS_PC * 3 * math.pi / 16
    rh = a / math.sqrt(2 ** (2 / 3) - 1)
    crossing = math.sqrt(rh ** 3 / (G_PC3_MSUN_GYR2 * mass))
    trh = .138 * number / math.log(.01 * number) * crossing
    stellar_trh = (.138 * single_number / math.log(.01 * single_number)
                   * math.sqrt(rh ** 3 / (G_PC3_MSUN_GYR2 * single_number)))
    return dict(binary_number=nb, dm_number=nd, total_number=number,
                total_mass_msun=mass, plummer_radius_pc=a,
                half_mass_radius_pc=rh, trh_gyr=trh,
                single_only_trh_gyr=stellar_trh)


def cases():
    result = []
    for task in range(1, 5):
        dm = int(task >= 3)
        ns = 1e6 if dm else 1e8
        for rt in ((5, 10) if task in (2, 4) else (0,)):
            for model, label in enumerate(MODELS):
                fraction = (1e-4 if dm else 1e-6) if model == 1 else 0.
                units = physical_units(ns, fraction, dm)
                result.append(dict(
                    name=f'{task}{"abcd"[model]}_{label}_rt{rt}', task=task,
                    model=model, gamma=.01, single_number=ns,
                    primordial_number_fraction=fraction, dm_ratio=dm,
                    dm_particle_ratio=.1, rt=rt, max_steps=1000000,
                    final_trh=12 / units['trh_gyr'] if task == 4 else 17.,
                    final_gyr=12. if task == 4 else 17 * units['trh_gyr'],
                    units=units))
    for gamma in (.1, .4):
        result.append(dict(result[0], name=f'1a_none_gamma{gamma}', gamma=gamma))
    return result


if __name__ == '__main__':
    import json
    print(json.dumps(cases(), indent=2))

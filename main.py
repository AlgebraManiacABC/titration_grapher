import sys
import numpy as np
from matplotlib import pyplot as plt


# import matplotlib.pyplot as plt
# from scipy.optimize import fsolve

def HH(pH=None, pKa=None, A=None, HA=None, ratio=None):
    '''
    pH = pKa + log(A/HA)
    :param pH:
    :param pKa:
    :param A:
    :param HA:
    :param ratio:
    :return:
    '''
    if pH is None:
        if ratio is not None:
            return pKa + np.log10(ratio)
        return pKa + np.log10(A/HA)
    if pKa is None:
        if ratio is not None:
            return pH - np.log10(ratio)
        return pH - np.log10(A/HA)
    if A is None and HA is not None:
        return np.power(10,pH - pKa + np.log10(HA))
    if HA is None and A is not None:
        return np.power(10,-(pH - pKa - np.log10(A)))
    if A is None and HA is None:
        return np.power(10,(pH - pKa))

def HH_avg(pKa1=None, pKa2=None, A1=None, A2=None, HA1=None, HA2=None):
    pKa_avg = np.average([pKa1,pKa2])
    log_innard = A1 * A2 * (1/HA1) * (1/HA2)
    return pKa_avg + np.log10(log_innard)

def round_to_closest(val: float, arr: list[float]) -> float:
    arr = np.array(arr)
    idx = np.argmin(np.abs(arr - val))
    return arr[idx]

def round_to_half(val: float) -> float:
    return np.floor(val * 2) / 2

def titrate(beaker_C, beaker_V, pKa_values, burette_C, adding_base=False, steps=1000) -> tuple[list[float], list[float]]:
    '''
    :param beaker_C: Concentration of the beaker solution (M)
    :param beaker_V: Volume of the beaker solution (mL)
    :param pKa_values: List of pKa values for the beaker solution
    :param burette_C: Concentration of the burette solution (M)
    :param burette_pH: pH of the burette solution
    :param steps: Resolution of the curve
    :return: [Volumes], [pH values]
    '''

    # Equivalence points for each proton
    n_protons = len(pKa_values)
    max_N = (beaker_V * len(pKa_values) * beaker_C) / burette_C
    eq_steps = np.linspace(0, max_N, steps) / beaker_V
    # print(eq_steps)

    HH_LIMIT = 2E-2 if len(pKa_values) > 2 else 1E-10

    pH_values = []
    for eq in eq_steps:
        local_eq = np.fmod(eq, 1.0)
        A = local_eq if adding_base else 1-local_eq
        HA = 1-local_eq if adding_base else local_eq
        if eq >= n_protons - HH_LIMIT:
            pH = float('inf')
        elif local_eq < HH_LIMIT:
            # Average prior and this if prior, else ???
            if eq < HH_LIMIT:
                pH = float('-inf')
            else:
                pH = float('nan')
        elif local_eq < 1 - HH_LIMIT:
            # Just HH
            # DO NOT CHANGE THIS PKA!!!! IT IS CORRECT!
            pKa = pKa_values[int(np.floor(eq))]
            pH = HH(pKa=pKa,A=A,HA=HA)
        else:
            # Average this and next if next, else ???
            if eq > n_protons - HH_LIMIT:
                pH = float('nan')
            else:
                pH = float('nan')
        pH_values.append(pH)

    pH_array = np.array(pH_values)
    nans = np.isnan(pH_array)
    if np.any(nans):
        # Get indices of valid values
        valid_idx = np.where(~nans)[0]
        # Interpolate
        pH_array[nans] = np.interp(
            np.where(nans)[0],  # x positions to interpolate
            valid_idx,  # x positions of known values
            pH_array[valid_idx]  # y values (pH)
        )

    return (eq_steps * beaker_V).tolist(), pH_array.tolist()

def plot_titration(volumes, pH_values, pKa_values, title='Titration', color='blue'):
    plt.figure()
    plt.plot(volumes, pH_values, color=color)
    for i, pKa in enumerate(pKa_values):
        label = None
        if i == 0:
            s = 'values' if len(pKa_values) > 1 else 'value'
            label = f'pKa {s}: {", ".join([f"{pk:.1f}" for pk in pKa_values])}'
        plt.axhline(y=pKa, color=color, linestyle='--', label=label)
    plt.xlabel('Volume (mL)')
    plt.ylabel('pH')
    plt.title(title)
    plt.ylim(1,14)
    plt.xlim(min(volumes), max(volumes))
    plt.legend()
    plt.show()

def main(argv) -> int:
    '''
    :param argv: sys.argv
    :return: exit code
    '''

    # CAPS
    pKa_values = [10.4]
    _ = titrate(1, 50, pKa_values, 1, False)
    plot_titration(_[0], _[1], pKa_values, 'Titration of CAPS with HCl', 'blue')

    # CHES
    pKa_values = [9.3]
    _ = titrate(1, 50, pKa_values, 1, False)
    plot_titration(_[0], _[1], pKa_values, 'Titration of CHES with HCl', 'green')

    # Tris base
    pKa_values = [8.1]
    _ = titrate(1, 50, pKa_values, 1, False)
    plot_titration(_[0], _[1], pKa_values, 'Titration of Tris base with HCl', 'purple')

    # Phosphoric Acid
    pKa_values = [2.12, 7.21, 12.32]
    _ = titrate(1, 50, pKa_values, 1, True)
    plot_titration(_[0], _[1], pKa_values, 'Titration of Phosphoric acid with NaOH', 'red')

    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))

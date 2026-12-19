# This python test will compare pynucastro conductivity results to
# conductivity results from microphysics. These results should be
# nearly the same since the pynucastro routine is based off the
# microphysics routine.

from types import SimpleNamespace

import numpy as np
from pytest import approx

import pynucastro as pyna
from pynucastro.conductivity.conductivity import Conductivity
from pynucastro.eos.stellar_eos import EOSState
from pynucastro.nucdata import Composition


def test_conductivity():

    dens = np.array([1e6, 1e6, 1e6, 1e4, 1e5, 1e5, 1e5, 1e5, 5e5, 1e-3, 1e2])
    temp = np.array([1e8, 7e5, 9e4, 1e8, 9e4, 4e5, 1e9, 1e8, 1e8, 1e7, 1e5])
    pele = np.array([6.2529583387E+22, 6.2074667480E+22, 6.2074645497E+22, 4.5877635859E+19, 6.4992264311E+20, 6.4992518472E+20, 4.2530008130E+21, 7.9828800264E+20, 9.0730909521E+21, 7.2335967687E+11, 6.8237711066E+15])
    xne = np.array([5.2392633599E+29, 5.2392633599E+29, 5.2392633599E+29, 3.0110708965E+27, 3.0110708965E+28, 3.0110708965E+28, 3.0129453446E+28, 3.0110708965E+28, 1.5055354483E+29, 5.2392633599E+20, 3.0110708965E+25])
    eta = np.array([2.2967424537E+01, 3.2898509039E+03, 2.5587746484E+04, -2.9586018754E-01, 4.4034448914E+03, 9.9077489838E+02, -1.8698307645E+00, 3.7001568375E+00, 1.0856568820E+01, -1.2585910967E+01, 4.0921093940E+01])
    K_microphys = np.array([6.7666095700E+16, 6.8768921132E+14, 8.8422157587E+13, 1.5632836713E+17, 4.3091722486E+12, 2.0464596770E+13, 4.8740758529E+19, 1.3848625801E+16, 1.6961256134E+16, 8.8664905308E+20, 4.0970382841E+09])

    X_in = {
        "p": [0.74, 0.74, 0.74, 0, 0, 0, 0, 0, 0, 0.74, 0],
        "he4": [0.24, 0.24, 0.24, 0.98, 0.89, 0.98, 0.98, 0.98, 0.98, 0.24, 0],
        "c12": [0.01, 0.01, 0.01, 0.01, 0.06, 0.01, 0.01, 0.01, 0.01, 0.01, 0.5],
        "o16": [0.01, 0.01, 0.01, 0.01, 0.05, 0.01, 0.01, 0.01, 0.01, 0.01, 0.5],
    }

    all_nuclei = ["n", "p", "he3", "he4", "c12", "n14", "o16", "ne20", "mg24",
                "si28", "s32", "ar36", "ca40", "ti44", "cr48", "fe52", "fe54", "ni56"]

    # Creating a species dictionary for easy lookup of pynucastro Nucleus objects
    nuc = {n: pyna.Nucleus(n) for n in all_nuclei}

    # Creating an array of zeros where the mass fractions will be held
    X = {n: np.zeros(dens.size) for n in all_nuclei}

    # Populating the mass fraction abundance array
    for n, abundances in X_in.items():
        X[n] = np.array(abundances)

    # Creating a simple namespace in place of the network object
    nuclei = [nuc[n] for n in all_nuclei]
    net = SimpleNamespace(unique_nuclei=nuclei)

    # Then, for each cell, run the conductivity module and compare K w/ pytest

    K_pynucastro = np.empty_like(K_microphys)

    for i in range(dens.size):

        comp_i = Composition(net.unique_nuclei)
        for n in all_nuclei:
            comp_i.X[nuc[n]] = X[n][i]

        state = EOSState(eta=eta[i], n_ele=xne[i], n_pos=0.0)

        K_pynucastro[i] = Conductivity.get_K(state, comp_i, dens[i], temp[i], pele[i], net)

    rel = np.abs(K_pynucastro/K_microphys - 1)

    assert K_pynucastro == approx(K_microphys, rel=1e-8, abs=0)

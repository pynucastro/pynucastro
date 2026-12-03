# This python test will compare pynucastro conductivity results to
# conductivity results from microphysics. These results should be
# nearly the same since the pynucastro routine is based off the
# microphysics routine.

# Test Created by Josh Martin 2026

import yt
import numpy as np
from pytest import approx
import pynucastro as pyna
from pynucastro.conductivity.conductivity import Conductivity
from pynucastro.nucdata import Composition
from pynucastro.eos.stellar_eos import EOSState
from types import SimpleNamespace

def test_conductivity():

    ds = yt.load("microphys_conductivity.stellar")

    dens = ds.all_data()[('boxlib', 'density')].d
    temp = ds.all_data()[('boxlib', 'temperature')].d
    conductivity = ds.all_data()[('boxlib', 'conductivity')].d
    pele = ds.all_data()[('boxlib', 'electron-positron pressure')].d
    xne = ds.all_data()[('boxlib', 'electron-positron number density')].d
    eta = ds.all_data()[('boxlib', 'electron degeneracy parameter')].d
    pres = ds.all_data()[('boxlib', 'pressure')].d
    h = ds.all_data()[('boxlib', 'specific_enthalpy')].d
    e = ds.all_data()[('boxlib', 'specific_energy')].d
    s = ds.all_data()[('boxlib', 'specific_entropy')].d
    K_microphys = ds.all_data()[('boxlib', 'conductivity')].d

    # plotfile species name -> pynucastro name
    to_pyna = {"hydrogen-1": "p", "proton": "p", "neutron": "n", "helium-3": "he3",
            "helium-4": "he4", "carbon-12": "c12", "nitrogen-14": "n14",
            "oxygen-16": "o16", "neon-20": "ne20", "magnesium-24": "mg24",
            "silicon-28": "si28", "sulfur-32": "s32", "argon-36": "ar36",
            "calcium-40": "ca40", "titanium-44": "ti44", "chromium-48": "cr48",
            "iron-52": "fe52", "iron-54": "fe54", "nickel-56": "ni56"}

    all_nuclei = ["n", "p", "he3", "he4", "c12", "n14", "o16", "ne20", "mg24",
                "si28", "s32", "ar36", "ca40", "ti44", "cr48", "fe52", "fe54", "ni56"]

    # Creating a species dictionary for easy lookup of pynucastro Nucleus objects
    nuc = {n: pyna.Nucleus(n) for n in all_nuclei}

    # Creating an array of zeros where the mass fractions will be held
    X = {n: np.zeros(dens.size) for n in all_nuclei}

    # Populating the mass fraction abundance array
    for plot_name, py_name in to_pyna.items():
        X[py_name] += ds.all_data()[("boxlib", f"X_{plot_name}")].d


    # Creating a simple namespace in place of the network object
    nuclei = [nuc[n] for n in all_nuclei]
    net = SimpleNamespace(unique_nuclei=nuclei)

    # Then, for each cell, run the conductivity module and compare K w/ pytest

    K_pynucastro = np.empty_like(K_microphys)

    for i in range(dens.size):
        
        comp_i = Composition(net.unique_nuclei)
        for n in all_nuclei:
            comp_i.X[nuc[n]] = X[n][i]
        
        #state = eos.pe_state(dens[i], temp[i], comp_i)
        state = EOSState(eta=eta[i], n_ele=xne[i], n_pos=0.0)

        K_pynucastro[i] = Conductivity.get_K(state, comp_i, dens[i], temp[i], pele[i], net)

    rel = np.abs(K_pynucastro/K_microphys - 1)

    print("max rel diff:", rel.max())
    assert K_pynucastro == approx(K_microphys, rel=1e-10, abs=0)
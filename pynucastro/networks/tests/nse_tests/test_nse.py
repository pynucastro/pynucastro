import numpy as np

import pytest

import pynucastro as pyna


class TestNSE:
    @pytest.fixture(scope="class")
    @classmethod
    def pynet(cls, reaclib_library):

        lib = reaclib_library.linking_nuclei(["p", "he4", "fe52",
                                              "co55", "ni56"])
        return pyna.NSENetwork(libraries=lib, use_unreliable_spins=False)

    @pytest.fixture(scope="class")
    @classmethod
    def upper_net_unreliable_spins(cls, tabular_library, reaclib_library):

        nuclei = ["p", "n", "cu72", "cu73", "ni72", "ni73"]
        tablib = tabular_library.linking_nuclei(nuclei)
        reaclib = reaclib_library.linking_nuclei(nuclei)

        lib = tablib + reaclib

        rates_to_remove = []
        for pair in lib.find_duplicate_links():
            for r in pair:
                if isinstance(r, pyna.rates.ReacLibRate):
                    rates_to_remove.append(r)
        for r in rates_to_remove:
            lib.remove_rate(r)

        return pyna.NSENetwork(libraries=lib, use_unreliable_spins=True)

    @pytest.fixture(scope="class")
    @classmethod
    def upper_net_reliable_spins(cls, tabular_library, reaclib_library):

        nuclei = ["p", "n", "cu72", "cu73", "ni72", "ni73"]
        tablib = tabular_library.linking_nuclei(nuclei)
        reaclib = reaclib_library.linking_nuclei(nuclei)

        lib = tablib + reaclib

        rates_to_remove = []
        for pair in lib.find_duplicate_links():
            for r in pair:
                if isinstance(r, pyna.rates.ReacLibRate):
                    rates_to_remove.append(r)
        for r in rates_to_remove:
            lib.remove_rate(r)

        return pyna.NSENetwork(libraries=lib, use_unreliable_spins=False)

    def test_nse_coul(self, pynet):

        rho = 1.0e7
        T = 6.0e9
        ye = 0.5

        nse_comp = pynet.get_comp_nse(rho, T, ye, use_coulomb_corr=True)

        nse_Xs = list(nse_comp.X.values())
        xsum = sum(nse_Xs)

        assert xsum == pytest.approx(1.0, rel=1.0e-10)

        expected = [np.float64(0.009431636446444635),
                    np.float64(0.44086518913753),
                    np.float64(0.007147845074176794),
                    np.float64(0.5187400045544519),
                    np.float64(0.02381532478739115)]

        assert nse_Xs == pytest.approx(expected, rel=1.0e-10)

    def test_nse_no_coul(self, pynet):

        rho = 1.0e7
        T = 6.0e9
        ye = 0.5

        nse_comp = pynet.get_comp_nse(rho, T, ye, use_coulomb_corr=False)

        nse_Xs = list(nse_comp.X.values())
        xsum = sum(nse_Xs)

        assert xsum == pytest.approx(1.0, rel=1.0e-10)

        expected = [np.float64(0.009095690590281055),
                    np.float64(0.4631172161979578),
                    np.float64(0.006712389668348958),
                    np.float64(0.5002629824653939),
                    np.float64(0.020811721077964862)]

        assert nse_Xs == pytest.approx(expected, rel=1.0e-10)

    def test_nse_all_spin(self, upper_net_unreliable_spins):

        rho = 1.0e9
        T = 1.0e9
        ye = 0.45  # neutron-rich environment

        nse_comp = upper_net_unreliable_spins.get_comp_nse(rho, T, ye, use_coulomb_corr=True)

        nse_Xs = list(nse_comp.X.values())
        xsum = sum(nse_Xs)

        assert xsum == pytest.approx(1.0, rel=1.0e-10)

        assert nse_Xs == pytest.approx([0, 0.0790697674418601, 0, 0, 0.9209302325578685, 0], rel=1.0e-10)

    def test_nse_reliable_spin(self, upper_net_reliable_spins):

        rho = 1.0e9
        T = 1.0e9
        ye = 0.45

        with pytest.raises(ValueError) as errorcode:
            upper_net_reliable_spins.get_comp_nse(rho, T, ye, use_coulomb_corr=True)

        assert errorcode.value.args[0] == 'The spin of Ni73 is determined by a weak experimental' + \
            ' or theoretical argument. Pass in use_unreliable_spins=True as a parameter to NSENetwork()' + \
            ' to override.'

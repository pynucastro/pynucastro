import importlib
import sys
from pathlib import Path

import pytest

import pynucastro as pyna


class TestPythonPartitionNetwork:
    @pytest.fixture(scope="class")
    @classmethod
    def pynet(cls, reaclib_library):

        fwd_reactions = reaclib_library.forward_for_detailed_balance(use_unreliable_spins=False)

        nuclei = ["p", "he4", "fe52", "ni56", "co55"]

        fwd_rates_lib = fwd_reactions.linking_nuclei(nuclist=nuclei,
                                                     with_reverse=False)

        derived = []
        for r in fwd_rates_lib.get_rates():
            d = pyna.DerivedRate(source_rate=r, use_pf=True, use_unreliable_spins=False)
            derived.append(d)

        der_rates_lib = pyna.Library(rates=derived)
        full_lib = fwd_rates_lib + der_rates_lib

        return pyna.PythonNetwork(libraries=[full_lib])

    def test_partition_rates(self, pynet):
        """test the rate evaluation with partition functions from the
        python network"""
        pynet.write_network("der_net.py")
        der_net = importlib.import_module("der_net")

        T = 5.e9
        tf = pyna.Tfactors(T)

        rate_eval = der_net.RateEval()

        # Need to first evaluate the corresponding source rate.
        der_net.Fe52_He4_to_p_Co55_reaclib(rate_eval, tf)
        der_net.Co55_p_to_Ni56_reaclib(rate_eval, tf)

        # Now evaluate the derived rate.
        der_net.Co55_p_to_He4_Fe52_derived(rate_eval, tf)
        der_net.Ni56_to_p_Co55_derived(rate_eval, tf)

        assert rate_eval.rates[der_net.RateIdx.Co55_p_to_He4_Fe52_derived] == pytest.approx(4.476797636519038, rel=1.e-10)

        assert rate_eval.rates[der_net.RateIdx.Ni56_to_p_Co55_derived] == pytest.approx(24168879.738240246, rel=1.e-10)

        T = 9.e9
        tf = pyna.Tfactors(T)

        rate_eval = der_net.RateEval()

        # Need to first evaluate the corresponding source rate.
        der_net.Fe52_He4_to_p_Co55_reaclib(rate_eval, tf)
        der_net.Co55_p_to_Ni56_reaclib(rate_eval, tf)

        # Now evaluate the derived rate.
        der_net.Co55_p_to_He4_Fe52_derived(rate_eval, tf)
        der_net.Ni56_to_p_Co55_derived(rate_eval, tf)

        assert rate_eval.rates[der_net.RateIdx.Co55_p_to_He4_Fe52_derived] == pytest.approx(15187.566108353036, rel=1.e-10)
        assert rate_eval.rates[der_net.RateIdx.Ni56_to_p_Co55_derived] == pytest.approx(436500527129.69183, rel=1.e-10)

        # clean up generated files if the test passed
        Path("der_net.py").unlink()
        # remove imported module from cache
        del der_net
        del sys.modules["der_net"]

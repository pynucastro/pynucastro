# unit tests for rates
import warnings

import pytest

import pynucastro as pyna


class TestPythonDerivedNetwork:
    @pytest.fixture(scope='class')
    @classmethod
    def pynet(cls, reaclib_library):

        fwd_reactions = reaclib_library.forward_for_detailed_balance(use_unreliable_spins=False)

        intermediate_nuclei = ['cr48', 'mn51', 'fe52', 'ni56', 'p', 'n', 'he4', 'co55']
        beta_decay_modes = ['fe54', 'fe55', 'fe54', 'fe56', 'cr56', 'mn56']

        all_nuclei = intermediate_nuclei + beta_decay_modes

        fwd_rates_lib = fwd_reactions.linking_nuclei(nuclist=all_nuclei, with_reverse=False)

        derived = []
        for r in fwd_rates_lib.get_rates():
            d = pyna.rates.DerivedRate(source_rate=r, use_pf=True, use_unreliable_spins=False)
            derived.append(d)

        der_rates_lib = pyna.Library(rates=derived)

        full_library = fwd_rates_lib + der_rates_lib

        pynet = pyna.PythonNetwork(libraries=full_library)
        return pynet

    @pytest.fixture(scope='class')
    @classmethod
    def pynet2(cls, reaclib_library):

        n14agf18 = reaclib_library.get_rate_by_name("n14(a,g)f18")
        n14_new = pyna.ModifiedRate(n14agf18, new_products=["ne20"],
                                    stoichiometry={pyna.Nucleus("he4"): 1.5})

        # To ignore stoichiometry warning.
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=UserWarning)
            new_n14_reverse = pyna.DerivedRate(source_rate=n14_new, use_pf=True, use_unreliable_spins=False)

        my_net = pyna.Library(rates=[n14_new, new_n14_reverse])
        pynet = pyna.PythonNetwork(libraries=my_net)
        return pynet

    def test_num_rates(self, pynet):
        assert len(pynet.rates) == 28

    def test_num_reaclib_rates(self, pynet):
        assert len(pynet.reaclib_rates) == 14

    def test_num_derived_rates(self, pynet):
        assert len(pynet.derived_rates) == 14

    def test_full_ydot_string(self, pynet):

        ostr = \
"""dYdt[jcr48] = (
      ( -rho*Y[jhe4]*Y[jcr48]*rate_eval.rates[RateIdx.Cr48_He4_to_Fe52_reaclib] +Y[jfe52]*rate_eval.rates[RateIdx.Fe52_to_He4_Cr48_derived] ) +
      ( -rho*Y[jhe4]*Y[jcr48]*rate_eval.rates[RateIdx.Cr48_He4_to_p_Mn51_reaclib] +rho*Y[jp]*Y[jmn51]*rate_eval.rates[RateIdx.Mn51_p_to_He4_Cr48_derived] )
   )

"""

        assert pynet.full_ydot_string(pyna.Nucleus("cr48")) == ostr

    def test_derived_function_string(self, pynet):

        ostr = \
"""@numba.njit()
def Fe52_to_p_Mn51_derived(rate_eval, tf):
    # Fe52 --> p + Mn51

    # Evaluate partition function terms
    # interpolating Mn51 partition function
    Mn51_log_pf = np.interp(tf.T9, xp=Mn51_temp_array, fp=Mn51_log_pf_array)

    # setting p log(partition function) to 0.0 by default, independent of T
    p_log_pf = 0.0

    # interpolating Fe52 partition function
    Fe52_log_pf = np.interp(tf.T9, xp=Fe52_temp_array, fp=Fe52_log_pf_array)

    net_log_pf = p_log_pf + Mn51_log_pf - Fe52_log_pf

    rate = 0.0

    # ths8r
    ln_set_rate =  61.747431326830096 + -85.61687077145397*tf.T9i + -36.1825*tf.T913i + 0.873042*tf.T913 \\
                         + -2.89731*tf.T9 + 0.364394*tf.T953 + 0.833333*tf.lnT9

    ln_set_rate += net_log_pf
    set_rate = np.exp(ln_set_rate)
    rate += set_rate

    rate_eval.rates[RateIdx.Fe52_to_p_Mn51_derived] = rate

"""

        r = pynet.get_rate("fe52_to_p_mn51_derived")
        assert r.function_string_py() == ostr

    def test_derived_modified_ydot_string(self, pynet2):
        ostr1 = \
"""dYdt[jhe4] = (
      ( + -1.5*rho*Y[jhe4]*Y[jn14]*rate_eval.rates[RateIdx.N14_1p5He4_to_Ne20_modified] + 1.5*Y[jne20]*rate_eval.rates[RateIdx.Ne20_to_1p5He4_N14_derived] )
   )

"""
        ostr2 = \
"""dYdt[jn14] = (
      ( -rho*Y[jhe4]*Y[jn14]*rate_eval.rates[RateIdx.N14_1p5He4_to_Ne20_modified] +Y[jne20]*rate_eval.rates[RateIdx.Ne20_to_1p5He4_N14_derived] )
   )

"""
        ostr3 = \
"""dYdt[jne20] = (
      ( +rho*Y[jhe4]*Y[jn14]*rate_eval.rates[RateIdx.N14_1p5He4_to_Ne20_modified] -Y[jne20]*rate_eval.rates[RateIdx.Ne20_to_1p5He4_N14_derived] )
   )

"""
        assert pynet2.full_ydot_string(pyna.Nucleus("he4")) == ostr1
        assert pynet2.full_ydot_string(pyna.Nucleus("n14")) == ostr2
        assert pynet2.full_ydot_string(pyna.Nucleus("ne20")) == ostr3

    def test_derived_modified_function_string(self, pynet2):

        ostr = \
"""@numba.njit()
def Ne20_to_1p5He4_N14_derived(rate_eval, tf):
    # Ne20 --> 1.5 He4 + N14

    # Evaluate partition function terms
    # setting He4 log(partition function) to 0.0 by default, independent of T
    He4_log_pf = 0.0

    # interpolating Ne20 partition function
    Ne20_log_pf = np.interp(tf.T9, xp=Ne20_temp_array, fp=Ne20_log_pf_array)

    # setting N14 log(partition function) to 0.0 by default, independent of T
    N14_log_pf = 0.0

    net_log_pf = He4_log_pf + N14_log_pf - Ne20_log_pf

    rate = 0.0

    # il10r
    ln_set_rate =  39.558271591943424 + -168.12244960208645*tf.T9i + -5.6227*tf.T913i

    ln_set_rate += net_log_pf
    set_rate = np.exp(ln_set_rate)
    rate += set_rate

    # il10r
    ln_set_rate =  25.855609591943427 + -162.31718960208644*tf.T9i

    ln_set_rate += net_log_pf
    set_rate = np.exp(ln_set_rate)
    rate += set_rate

    # il10n
    ln_set_rate =  47.19267159194342 + -157.15684960208645*tf.T9i + -36.2504*tf.T913i \\
                         + -5.0*tf.T953 + 0.833333*tf.lnT9

    ln_set_rate += net_log_pf
    set_rate = np.exp(ln_set_rate)
    rate += set_rate

    rate_eval.rates[RateIdx.Ne20_to_1p5He4_N14_derived] = rate

"""

        # To ignore partition function warning.
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=UserWarning)

            r = pynet2.get_rate_by_name("ne20(g,a)n14")
            assert r.function_string_py() == ostr

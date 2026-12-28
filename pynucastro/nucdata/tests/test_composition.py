# unit tests for networks
import numpy as np
import pytest
from numpy.testing import assert_allclose
from pytest import approx

import pynucastro as pyna
from pynucastro.nucdata import Composition, Nucleus


class TestComposition:
    @pytest.fixture(scope="class")
    @classmethod
    def nuclei(cls):
        return [Nucleus("h1"),
                Nucleus("he4"),
                Nucleus("c12"),
                Nucleus("o16"),
                Nucleus("n14"),
                Nucleus("ca40")]

    @pytest.fixture(scope="class")
    @classmethod
    def comp(cls, nuclei):
        return Composition(nuclei)

    def test_getitem(self, comp):
        n = Nucleus("he4")
        assert comp["he4"] == comp[n] == comp.X[n]

    def test_setter_and_getting(self, comp):
        comp.set_all(1.e-16)
        assert comp.X == {Nucleus("H1"): 1e-16, Nucleus("He4"): 1e-16, Nucleus("C12"): 1e-16,
                          Nucleus("O16"): 1e-16, Nucleus("N14"): 1e-16, Nucleus("Ca40"): 1e-16}

        comp.X[Nucleus("H1")] = 1.0

        assert comp.X == {Nucleus("H1"): 1.0, Nucleus("He4"): 1e-16, Nucleus("C12"): 1e-16,
                          Nucleus("O16"): 1e-16, Nucleus("N14"): 1e-16, Nucleus("Ca40"): 1e-16}

    def test_A(self, comp):
        assert comp.A == {Nucleus("H1"): 1, Nucleus("He4"): 4, Nucleus("C12"): 12,
                          Nucleus("O16"): 16, Nucleus("N14"): 14, Nucleus("Ca40"): 40}

    def test_Z(self, comp):
        assert comp.Z == {Nucleus("H1"): 1, Nucleus("He4"): 2, Nucleus("C12"): 6,
                          Nucleus("O16"): 8, Nucleus("N14"): 7, Nucleus("Ca40"): 20}

    def get_nuclei(self, comp):
        assert comp.get_nuclei() == [Nucleus("H1"), Nucleus("He4"), Nucleus("C12"),
                                     Nucleus("O16"), Nucleus("N14"), Nucleus("Ca40")]

    def test_solar(self, comp):
        comp.set_solar_like()

        xsum = sum(comp.values())

        assert xsum == approx(1.0)
        assert comp["h1"] == approx(0.7)

    def test_half_life_thresh(self):

        # na18 is very short lived
        comp = pyna.Composition(["p", "he4", "c12", "na18"])
        comp.set_solar_like()

        assert comp["na18"] == approx(0.01)
        assert comp["c12"] == approx(0.01)

        comp.set_solar_like(half_life_thresh=1.e-10)

        assert comp["na18"] == 0.0
        assert comp["c12"] == approx(0.01010101)

    def test_set_all(self, nuclei, comp):
        val = 1.0/len(nuclei)
        comp.set_all(1.0/len(nuclei))
        for x in comp.values():
            assert x == val

    def test_set_nuc(self, nuclei, comp):
        n = nuclei[0]
        comp.set_nuc(n.raw, 0.55)
        assert comp[n] == 0.55

    def test_set_molar(self, comp):
        comp.set_molar(Nucleus("n14"), 0.06)
        assert comp[Nucleus("n14")] == approx(0.06 * 14)

    def test_get_molar(self, comp):
        comp.set_solar_like(Z=0.02)
        molar = comp.get_molar()
        assert molar[Nucleus("he4")] == approx((0.3-0.02)/4.0)

    def test_get_array(self, comp):
        comp.set_solar_like(Z=0.02)
        Xs = comp.get_array()
        assert_allclose(Xs, np.array([0.7, 0.28, 0.005, 0.005, 0.005, 0.005]),
                        rtol=1.e-14, atol=1.e-30)

    def test_get_molar_array(self, comp):
        comp.set_solar_like(Z=0.02)
        Ys = comp.get_molar_array()
        assert_allclose(Ys, np.array([7.00000000e-01, 7.00000000e-02,
                                      4.16666667e-04, 3.12500000e-04,
                                      3.57142857e-04, 1.25000000e-04]),
                        rtol=1.e-7, atol=1.e-20)

    def test_set_dict(self, comp):
        rng = np.random.default_rng()
        Xs = rng.random(size=6)
        d = dict(zip(["h1", "he4", "c12", "o16", "n14", "ca40"], Xs))
        comp.set_dict(d)
        got_Xs = comp.get_array()
        assert_allclose(got_Xs, Xs, rtol=1.e-14, atol=1.e-30)

    def test_set_molar_dict(self, comp):
        rng = np.random.default_rng()
        Ys = rng.random(size=6)
        d = dict(zip(["h1", "he4", "c12", "o16", "n14", "ca40"], Ys))
        comp.set_molar_dict(d)
        got_Ys = comp.get_molar_array()
        assert_allclose(got_Ys, Ys, rtol=1.e-14, atol=1.e-30)

    def test_set_equal(self, nuclei, comp):
        comp.set_equal()
        assert comp["o16"] == approx(1.0 / len(nuclei))

    def test_set_random(self, comp):
        comp.set_random(seed=0)
        assert comp["C12"] == approx(0.005076173651329372)

    def test_set_andnormalize(self, comp):
        names = ["H1", "He4", "C12", "O16", "N14", "Ca40"]
        for nuc, X in zip(names, range(1, len(names)+1)):
            comp.set_nuc(Nucleus(nuc), X)

        assert comp.X == {Nucleus("H1"): 1, Nucleus("He4"): 2, Nucleus("C12"): 3,
                          Nucleus("O16"): 4, Nucleus("N14"): 5, Nucleus("Ca40"): 6}
        comp.normalize()

        assert comp.X[Nucleus("H1")] == approx(0.047619047619047616)
        assert comp.X[Nucleus("He4")] == approx(0.09523809523809523)
        assert comp.X[Nucleus("C12")] == approx(0.14285714285714285)
        assert comp.X[Nucleus("O16")] == approx(0.19047619047619047)
        assert comp.X[Nucleus("N14")] == approx(0.23809523809523808)
        assert comp.X[Nucleus("Ca40")] == approx(0.2857142857142857)


class TestCompositionVars:
    @pytest.fixture(scope="class")
    @classmethod
    def nuclei(cls):
        return [Nucleus("h1"),
                Nucleus("he4"),
                Nucleus("c12"),
                Nucleus("fe56")]

    @pytest.fixture(scope="class")
    @classmethod
    def comp(cls, nuclei):
        c = Composition(nuclei)
        c.set_equal()
        return c

    def test_abar(self, comp):

        # 1/Abar = sum_k X_k / A_k
        Abar_inv = sum(comp[n] / n.A for n in comp)
        assert 1.0 / Abar_inv == approx(comp.abar)

    def test_zbar(self, comp):

        # Zbar = Abar sum_k Z_k X_k / A_k
        Abar_inv = sum(comp[n] / n.A for n in comp)
        Zbar = 1.0 / Abar_inv * sum(comp[n] * n.Z / n.A for n in comp)
        assert Zbar == approx(comp.zbar)

    def test_ye(self, comp):

        # Ye = sum_k Z_k X_k / A_k
        Ye = sum(comp[n] * n.Z / n.A for n in comp)
        assert Ye == approx(comp.ye)


class TestCompBinning:
    """this example has several cases where there are multiple matches
    with the same A, so we exercise the secondary check on Z"""

    @pytest.fixture(scope="class")
    @classmethod
    def nuclei(cls):
        return [Nucleus("p"),
                Nucleus("c12"),
                Nucleus("c13"),
                Nucleus("he4"),
                Nucleus("o14"),
                Nucleus("n14"),
                Nucleus("cr48"),
                Nucleus("fe52"),
                Nucleus("fe56"),
                Nucleus("cr56"),
                Nucleus("co56"),
                Nucleus("zn60")]

    @pytest.fixture(scope="class")
    @classmethod
    def comp(cls, nuclei):
        c = Composition(nuclei)
        c.set_equal()
        return c

    def test_bin_as(self, nuclei, comp, capsys):

        new_nuclei = [Nucleus("he4"),
                      Nucleus("ti44"),
                      Nucleus("c12"),
                      Nucleus("ni56"),
                      Nucleus("fe56")]

        c_new = comp.bin_as(new_nuclei, verbose=True)

        captured = capsys.readouterr()

        output = """storing p as He4
storing C12 as C12
storing C13 as C12
storing He4 as He4
storing O14 as C12
storing N14 as C12
storing Cr48 as Ti44
storing Fe52 as Ti44
storing Fe56 as Fe56
storing Cr56 as Fe56
storing Co56 as Fe56
storing Zn60 as Ni56
"""

        assert captured.out == output

        # we should retain the original order of the nuclei
        for input_nuc, output_nuc in zip(new_nuclei, c_new.keys()):
            assert input_nuc == output_nuc

        assert c_new.get_sum_X() == approx(comp.get_sum_X())

        orig_X = 1.0 / len(nuclei)

        # we should have placed p and He4 into He4
        assert c_new[Nucleus("he4")] == approx(2.0 * orig_X)

        # we should have placed C12, C13, N14, O14 into C12
        assert c_new[Nucleus("c12")] == approx(4.0 * orig_X)

        # we should have placed Cr48 and Fe52 into Ti44
        assert c_new[Nucleus("ti44")] == approx(2.0 * orig_X)

        # we should have placed Cr56, Co56, and Fe56 into Fe56
        assert c_new[Nucleus("fe56")] == approx(3.0 * orig_X)

        # we should have placed Zn60 into Ni56
        assert c_new[Nucleus("ni56")] == approx(orig_X)


class TestCompBinning2:
    """a more extreme example -- we'll be into a composition where
    none of the original nuclei are present"""
    @pytest.fixture(scope="class")
    @classmethod
    def nuclei(cls):
        return [Nucleus("d"),
                Nucleus("he3"),
                Nucleus("he4"),
                Nucleus("he5"),
                Nucleus("c12"),
                Nucleus("o14"),
                Nucleus("o15"),
                Nucleus("o16"),
                Nucleus("o17"),
                Nucleus("o18")]

    @pytest.fixture(scope="class")
    @classmethod
    def comp(cls, nuclei):
        c = Composition(nuclei)
        c.set_equal()
        return c

    def test_bin_as(self, nuclei, comp):

        new_nuclei = [Nucleus("p"), Nucleus("n14"), Nucleus("f18")]
        c_new = comp.bin_as(new_nuclei)

        assert c_new.get_sum_X() == approx(comp.get_sum_X())

        orig_X = 1.0 / len(nuclei)

        # we should have placed d, He3. He4. He5, and C12 into p
        assert c_new["p"] == approx(5.0 * orig_X)

        # we should have placed O14, O15, O16, and O17 into N14
        assert c_new["n14"] == approx(4.0 * orig_X)

        # we should have placed O18 into F18
        assert c_new["f18"] == approx(orig_X)


class TestCompBinning3:
    """an example where we exclude Ni56 from the binning."""
    @pytest.fixture(scope="class")
    @classmethod
    def nuclei(cls):
        nuc_list = pyna.get_nuclei_in_range("Fe", A_range=[52, 58])
        nuc_list += pyna.get_nuclei_in_range(Z_range=[28, 28], A_range=[56, 58])
        return nuc_list

    @pytest.fixture(scope="class")
    @classmethod
    def comp(cls, nuclei):
        c = Composition(nuclei)
        c.set_equal()
        return c

    def test_bin_as(self, nuclei, comp):
        """first bin without exclusion"""

        new_nuclei = [Nucleus("fe52"), Nucleus("fe54"), Nucleus("ni56")]

        c_new = comp.bin_as(new_nuclei)

        assert c_new.get_sum_X() == approx(comp.get_sum_X())

        orig_X = 1.0 / len(nuclei)

        # we should have placed fe52, fe53 into fe52
        assert c_new[Nucleus("fe52")] == approx(2.0 * orig_X)

        # we should have placed fe54, fe55 into fe54
        assert c_new[Nucleus("fe54")] == approx(2.0 * orig_X)

        # everything else should be ni56
        assert c_new[Nucleus("ni56")] == approx(6.0 * orig_X)

    def test_bin_as_exclude(self, nuclei, comp):
        """exclude Ni56"""

        new_nuclei = [Nucleus("fe52"), Nucleus("fe54"), Nucleus("ni56")]

        c_new = comp.bin_as(new_nuclei, exclude=[Nucleus("ni56")])

        assert c_new.get_sum_X() == approx(comp.get_sum_X())

        orig_X = 1.0 / len(nuclei)

        # we should have placed fe52, fe53 into fe52
        assert c_new["fe52"] == approx(2.0 * orig_X)

        # we should have placed fe54, fe55, fe56, fe57, fe58, ni57, ni58 into fe54
        assert c_new["fe54"] == approx(7.0 * orig_X)

        # only ni56 should be ni56
        assert c_new["ni56"] == approx(orig_X)


class TestCompBinning4:
    """this example tests how binning jives with NSE protons"""

    @pytest.fixture(scope="class")
    @classmethod
    def nuclei(cls):
        return [Nucleus("n"),
                Nucleus("p"),
                Nucleus("p_nse"),
                Nucleus("he4"),
                Nucleus("c12"),
                Nucleus("fe52")]

    @pytest.fixture(scope="class")
    @classmethod
    def comp(cls, nuclei):
        c = Composition(nuclei)
        c.set_equal()
        return c

    def test_bin_as(self, nuclei, comp, capsys):

        new_nuclei = [Nucleus("n"),
                      Nucleus("p"),
                      Nucleus("he4"),
                      Nucleus("c12"),
                      Nucleus("fe52")]

        c_new = comp.bin_as(new_nuclei, verbose=True)

        captured = capsys.readouterr()

        output = """storing n as n
storing p as p
storing p_nse as p
storing He4 as He4
storing C12 as C12
storing Fe52 as Fe52
"""

        assert captured.out == output

        assert c_new.get_sum_X() == approx(comp.get_sum_X())

        orig_X = 1.0 / len(nuclei)

        # we should have placed p and p_nse into p
        assert c_new[Nucleus("p")] == approx(2.0 * orig_X)

        # we should have kept all other nuclei constant
        assert c_new[Nucleus("he4")] == approx(orig_X)
        assert c_new[Nucleus("c12")] == approx(orig_X)
        assert c_new[Nucleus("fe52")] == approx(orig_X)

    def test_reverse_bin_as(self, nuclei, capsys):

        orig_nuclei = [Nucleus("n"),
                       Nucleus("p"),
                       Nucleus("he4"),
                       Nucleus("c12"),
                       Nucleus("fe52")]

        c = Composition(orig_nuclei)
        c.set_equal()

        c_new = c.bin_as(nuclei, verbose=True)

        captured = capsys.readouterr()

        output = """storing n as n
storing p as p_nse
storing He4 as He4
storing C12 as C12
storing Fe52 as Fe52
initializing p as 0
"""

        assert captured.out == output

        assert c_new.get_sum_X() == approx(c.get_sum_X())

        orig_X = 1.0 / len(orig_nuclei)

        # we should have initialized p_nse with p
        assert c_new[Nucleus("p_nse")] == approx(orig_X)

        # and emptied out p
        assert c_new[Nucleus("p")] == approx(0)

        # we should have kept all other nuclei constant
        assert c_new[Nucleus("he4")] == approx(orig_X)
        assert c_new[Nucleus("c12")] == approx(orig_X)
        assert c_new[Nucleus("fe52")] == approx(orig_X)

    def test_reverse_reverse_bin_as(self, capsys):

        orig_nuclei = [Nucleus("n"),
                       Nucleus("p"),
                       Nucleus("he4"),
                       Nucleus("c12"),
                       Nucleus("fe52")]

        nuclei = [Nucleus("n"),
                  Nucleus("p_nse"),
                  Nucleus("p"),
                  Nucleus("he4"),
                  Nucleus("c12"),
                  Nucleus("fe52")]

        c = Composition(orig_nuclei)
        c.set_equal()

        c_new = c.bin_as(nuclei, verbose=True)

        captured = capsys.readouterr()

        output = """storing n as n
storing p as p_nse
storing He4 as He4
storing C12 as C12
storing Fe52 as Fe52
initializing p as 0
"""

        assert captured.out == output

        assert c_new.get_sum_X() == approx(c.get_sum_X())

        orig_X = 1.0 / len(orig_nuclei)

        # we should have initialized p_nse with p
        assert c_new[Nucleus("p_nse")] == approx(orig_X)

        # and emptied out p
        assert c_new[Nucleus("p")] == approx(0)

        # we should have kept all other nuclei constant
        assert c_new[Nucleus("he4")] == approx(orig_X)
        assert c_new[Nucleus("c12")] == approx(orig_X)
        assert c_new[Nucleus("fe52")] == approx(orig_X)

    def test_bin_as_identical(self, nuclei, comp, capsys):

        new_nuclei = [Nucleus("n"),
                      Nucleus("p_nse"),
                      Nucleus("p"),
                      Nucleus("he4"),
                      Nucleus("c12"),
                      Nucleus("fe52")]

        comp[Nucleus("p")] += 0.003
        comp[Nucleus("p_nse")] -= 0.003

        c_new = comp.bin_as(new_nuclei, verbose=True)

        captured = capsys.readouterr()

        output = """storing n as n
storing p as p
storing p_nse as p_nse
storing He4 as He4
storing C12 as C12
storing Fe52 as Fe52
"""

        assert captured.out == output

        assert c_new.get_sum_X() == approx(comp.get_sum_X())

        orig_X = 1.0 / len(nuclei)

        # we should have kept all nuclei constant
        assert c_new[Nucleus("p")] == approx(orig_X + 0.003)
        assert c_new[Nucleus("p_nse")] == approx(orig_X - 0.003)
        assert c_new[Nucleus("he4")] == approx(orig_X)
        assert c_new[Nucleus("c12")] == approx(orig_X)
        assert c_new[Nucleus("fe52")] == approx(orig_X)

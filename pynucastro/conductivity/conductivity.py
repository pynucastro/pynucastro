"""Thermal conductivity and opacity for stellar plasmas

Ported from the Microphysics conductivity routine
"""

import numpy as np

from pynucastro.constants import constants


class Conductivity:
    """Computing the thermal conductivity from radiative and conductive opacities"""

    @staticmethod
    def get_K(state, comp, rho, temp, pep, net):
        """Return the thermal conductivity in erg/cm/K/s

        The radiative opacity (orad) and conductive opacity (ocond) are combined
        into a total opacity (opac), which is converted into a conductivity using
        the temperature (temp) and density (rho)

        Parameters
        ----------
        state : object
            Thermodynamic state providing n_ele, n_pos, and eta.
            The result is also stored in the state object as
            'state.conductivity'

        comp : object
            Composition providing mass fractions via 'comp.X[nuc]'

        rho : float
            Density in g/cm**3

        temp : float
            Temperature in K

        pep : float
            Electron-positron pressure used in the Christy opacity 'ochrs'

        net : object
            Network providing 'unique_nuclei'.

        Returns
        -------
        float
            Thermal conductivity in erg/cm/K/s.
        """
        # --- Unpacking Input ---
        xmass = np.array([comp.X[nuc] for nuc in net.unique_nuclei])  # mass fractions of the composition
        xne = state.n_ele + state.n_pos  # elecron-positron number density (in 1/cm**3)
        eta = state.eta  # electron degeneracy parameter (chem potential / k T)

        zion = np.array([nuc.Z for nuc in net.unique_nuclei])
        aion = np.array([nuc.A for nuc in net.unique_nuclei])

        aion_inv = 1/aion

        # --- Output ---
        # orad   = radiation contribution to the opacity (in cm**2/g)
        # ocond  = conductive contribution to the opacity (in cm**2/g)
        # opac   = the total opacity (in cm**2/g)
        # conductivity = thermal conductivity (in erg/cm/K/sec)

        # ---Various Physical and Derived Constants---
        # con2 = con1*sqrt(4*pi*e*e/me)
        # meff = hbar/(me*c)*(3*pi**2)**(1/3)
        # weid = (pi*kerg)**2/(3*me)
        # iec  = 4*e**4*me/(3*pi*hbar**3)
        # xec  = hbar/kerg*e*sqrt(4*pi/me)

        zbound = 0.1e0
        t7peek = 1.0e20
        k2c = 4.0/3.0*constants.a*constants.c_light
        meff = 1.194648642401440e-10
        weid = 6.884326138694269e-5
        iec = 1.754582332329132e16
        xec = 4.309054377592449e-7
        rt3 = 1.7320508075688772e0
        con2 = 1.07726359439811217e-7

        # switches for the iben & christy regimes
        t6_switch1 = 0.5
        t6_switch2 = 0.9

        # --- Initialize ---
        opac = 0.0e0
        orad = 0.0e0
        ocond = 0.0e0
        oiben1 = 0.0e0
        oiben2 = 0.0e0
        ochrs = 0.0e0
        oh = 0.0e0
        ov = 0.0e0
        zbar = 0.0e0
        ytot1 = 0.0e0

        # Set the Composition Variables
        w = np.zeros(6)

        # The idea here is that w[0] is H, w[1] is He, and w[2] is metals
        # The w, zbar, and ytot1 calculations from microphysics have been
        # vectorized here
        iz = np.clip(zion.astype(int), 1, 3) - 1
        ymass = xmass * aion_inv

        w[:3] += np.bincount(iz, weights=xmass, minlength=3)
        w[3:] += np.bincount(iz, weights=zion**2 * ymass, minlength=3)

        zbar += np.sum(zion * ymass)
        ytot1 = np.sum(ymass)

        abar = 1.0e0/ytot1
        zbar = zbar * abar
        t6 = temp * 1.0e-6

        xh = w[0]
        xhe = w[1]
        xz = w[2]

        # --- Radiative Section ---
        # from iben apj 196 525 1975

        if (xh < 1.0e-5):
            xmu = max(1.0e-99, w[3] + w[4] + w[5] - 1.0e0)
            xkc = np.power((2.019e-4 * rho / np.power(t6, 1.7)), 2.425)
            xkap = 1.0 + xkc * (1.0 + xkc/24.55)
            xkb = 3.86 + 0.252 * np.sqrt(xmu) + 0.018*xmu
            xka = 3.437 * (1.25 + 0.488*np.sqrt(xmu) + 0.092*xmu)
            dbar = np.exp(-xka + xkb*np.log(t6))
            oiben1 = xkap * np.power(rho/dbar, 0.67)

        if not ((xh >= 1.0e-5) and (t6 < t6_switch1)) and \
           not ((xh < 1.0e-5) and (xz > zbound)):
            if (t6 > t6_switch1):
                d0log = -(3.868 + 0.806*xh) + 1.8*np.log(t6)
            else:
                d0log = -(3.868 + 0.806*xh) + (3.42 - 0.52*xh)*np.log(t6)
            xka1 = 2.809 * np.exp(-(1.74 - 0.755*xh) * np.power(np.log10(t6) - 0.22 + 0.1375*xh, 2))
            xkw = 4.05 * np.exp(-(0.306 - 0.04125*xh) * np.power(np.log10(t6) - 0.18 + 0.1625*xh, 2))
            xkaz = 50.0*xz*xka1 * np.exp(-0.5206*np.power((np.log(rho)-d0log)/xkw, 2))
            dbar2log = -(4.283 + 0.7196*xh) + 3.86*np.log(t6)
            dbar1log = -5.296 + 4.833*np.log(t6)
            dbar1log = min(dbar1log, dbar2log)
            oiben2 = np.power(rho/np.exp(dbar1log), 0.67) * np.exp(xkaz)

        # from christy apj 144 108 1966
        if ((t6 < t6_switch2) and (xh >= 1.0e-5)):
            t4 = temp * 1.0e-4
            t4r = np.sqrt(t4)
            t44 = t4*t4*t4*t4
            t45 = t44 * t4
            t46 = t45 * t4
            ck1 = 2.0e6/t44 + 2.1*t46
            ck3 = 4.0e-3/t44 + 2.0e-4/np.power(rho, 0.25)
            ck2 = 4.5*t46 + 1.0/(t4*ck3)
            ck4 = 1.4e3*t4 + t46
            ck5 = 1.0e6 + 0.1*t46
            ck6 = 20.0*t4 + 5.0*t44 + t45
            xkcx = xh*(t4r/ck1 + 1.0/ck2)
            xkcy = xhe*(1.0/ck4 + 1.5/ck5)
            xkcz = xz*(t4r/ck6)
            ochrs = pep * (xkcx + xkcy + xkcz)

        # opacity in the presence of hydrogen
        if (xh >= 1.0e-5):
            if (t6 < t6_switch1):
                orad = ochrs
            elif (t6 <= t6_switch2):
                orad = 2.0*(ochrs*(1.5 - t6) + oiben2*(t6-1.0))
            else:
                orad = oiben2

        # opacity in the absence of hydrogen
        else:
            if (xz > zbound):
                orad = oiben1
            else:
                orad = oiben1*(xz/zbound) + oiben2*((zbound-xz)/zbound)

        # add in the compton scattering opacity, weaver et al. apj 1978 225 1021
        th = min(511.0, temp * 8.617e-8)
        fact = 1.0 + 2.75e-2*th - 4.88e-5*th*th
        facetax = 1.0e100

        if (eta <= 500.0):
            facetax = np.exp(0.522*eta - 1.563)

        faceta = 1.0 + facetax
        ocompt = 6.65205e-25/(fact * faceta) * xne/rho
        orad += ocompt

        # cutoff radiative opacity when 4kt/hbar is less than the plasma freq
        tcut = con2 * np.sqrt(xne)
        if (temp < tcut):
            if (tcut > 200.0*temp):
                orad = orad * 2.658e86
            else:
                cutfac = np.exp(tcut/temp - 1.0)
                orad = orad * cutfac

        # fudge molecular opacity for low temps
        xkf = t7peek * rho * np.power(temp * 1.0e-7, 4)
        orad = xkf * orad/(xkf + orad)

        # --- Conductivity Section ---
        # drel is the dividing line between nondegenerate and degenerate regions,
        # taken from clayton eq. 2-34. if the density is larger than drel, then
        # use the degenerate expressions. if the density is smaller than
        # drelim, use the non-degenerate formulas. in between drel and drelim,
        # apply a smooth blending of the two.

        dlog10 = np.log10(rho)

        drel = 2.4e-7 * zbar/abar * temp * np.sqrt(temp)
        if (temp <= 1.0e5):
            drel = drel * 15.0

        drel10 = np.log10(drel)
        drelim = drel10 + 1.0

        # from iben apj 196 525 1975 for non-degenerate regimes
        if (dlog10 < drelim):
            zdel = xne/(constants.N_A*t6*np.sqrt(t6))
            zdell10 = np.log10(zdel)
            eta0 = np.exp(-1.20322 + (2.0/3.0)*np.log(zdel))
            eta02 = eta0 * eta0

            # thpl factor
            if (zdell10 < 0.645):
                thpl = -7.5668 + np.log(zdel * (1.0 + 0.024417*zdel))
            else:
                if (zdell10 < 2.5):
                    thpl = -7.58110 + np.log(zdel*(1.0 + 0.02804*zdel))
                    if (zdell10 >= 2.0):
                        thpla = thpl
                        thpl = -11.0742 + np.log(zdel * zdel * (1.0 + 9.376/eta02))
                        thpl = 2.0*((2.5-zdell10)*thpla + (zdell10-2.0)*thpl)
                else:
                    thpl = -11.0742 + np.log(zdel*zdel*(1.0 + 9.376/eta02))

            # prefac and walf factors
            if (zdell10 < 2.0):
                pefac = 1.0 + 0.021876*zdel
                if (zdell10 > 1.5):
                    pefacal = np.log(pefac)
                    pefacl = np.log(0.4 * eta0 + 1.64496/eta0)
                    cfac1 = 2.0 - zdell10
                    cfac2 = zdell10 - 1.5
                    pefac = np.exp(2.0 * (cfac1*pefacal + cfac2*pefacl))
            else:
                pefac = 0.4 * eta0 + 1.64496/eta0

            if (zdel < 40.0):
                dnefac = 1.0 + zdel * (3.4838e-4 * zdel - 2.8966e-2)
            else:
                dnefac = 1.5/eta0 * (1.0 - 0.8225/eta02)

            wpar2 = 9.24735e-3 * zdel * (rho * constants.N_A * (w[3]+w[4]+w[5])/xne + dnefac)/(np.sqrt(t6)*pefac)
            walf = 0.5 * np.log(wpar2)
            walf10 = 0.5 * np.log10(wpar2)

            # thx, thy, and thc factors
            if (walf10 <= -3.0):
                thx = np.exp(2.413 - 0.124*walf)
            elif (walf10 <= -1.0):
                thx = np.exp(0.299 - walf*(0.745 + 0.0456*walf))
            else:
                thx = np.exp(0.426 - 0.558*walf)

            if (walf10 <= -3.0):
                thy = np.exp(2.158 - 0.111*walf)
            elif (walf10 <= 0.0):
                thy = np.exp(0.553 - walf*(0.55 + 0.0299*walf))
            else:
                thy = np.exp(0.553 - 0.6*walf)

            if (walf10 <= -2.5):
                thc = np.exp(2.924 - 0.1*walf)
            elif (walf10 <= 0.5):
                thc = np.exp(1.6740 - walf*(0.511 + 0.0338*walf))
            else:
                thc = np.exp(1.941 - 0.785*walf)

            oh = (xh*thx + xhe*thy + w[5]*1.0/3.0*thc) / (t6*np.exp(thpl))

        # from yakovlev & urpin soviet astro 1980 24 303 and
        # potekhin et al. 1997 aa 323 415 for degenerate regimes
        if (dlog10 > drel10):
            xmas = meff * np.cbrt(xne)
            ymas = np.sqrt(1.0 + xmas*xmas)
            wfac = weid * temp/ymas * xne
            cint = 1.0

            # ion-electron collision frequency and the thermal conductivity
            vie = iec * zbar * ymas * cint
            cie = wfac/vie

            # electron-electron collision frequency and thermal conductivity
            tpe = xec * np.sqrt(xne/ymas)
            yg = rt3 * tpe/temp
            xrel = 1.009 * np.cbrt(zbar/abar * rho * 1.0e-6)
            beta2 = xrel*xrel/(1.0 + xrel*xrel)
            jy = (1.0 + 6.0/(5.0*xrel*xrel) + 2.0/(5.0 * np.power(xrel, 4))) * \
                (np.power(yg, 3) / (3.0 * np.power(1.0 + 0.07414*yg, 3)) *
                np.log((2.81 - 0.810*beta2 + yg)/yg) + np.power(np.pi, 5.0/6.0) *
                np.power(yg/(13.91 + yg), 4))
            vee = 0.511 * temp * temp * xmas/(ymas*ymas) * np.sqrt(xmas/ymas) * jy
            cee = wfac/vee

            # total electron thermal conductivity and conversion to an opacity
            ov1 = cie * cee/(cee + cie)
            ov = k2c/(ov1*rho) * temp*temp*temp

        # blend the opacities in the intermediate region
        if (dlog10 <= drel10):
            ocond = oh
        elif ((dlog10 > drel10) and (dlog10 < drelim)):
            x = rho
            x1 = np.power(10.0, drel10)
            x2 = np.power(10.0, drelim)
            alfa = (x-x2)/(x1-x2)
            beta = (x-x1)/(x2-x1)
            ocond = alfa*oh + beta*ov
        elif (dlog10 >= drelim):
            ocond = ov

        # total opacity
        opac = orad * ocond / (ocond + orad)

        state.conductivity = k2c * temp*temp*temp / (opac * rho)

        return state.conductivity

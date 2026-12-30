# Changelog

## 3.3.0

  * `AmrexAstroCxxNetwork` / `SimpleCxxNetwork` / `FortranNetwork` /
    `BaseCxxNetwork` :

    * skip ∂λ_weak / ∂Y_e Jacobian correction when it is zero (#1638)
    * add autodiff for screening to `SimpleCxxNetwork` (#1656)
    * update fundamental constants in `SimpleCxxNetwork` and
      `FortranNetwork` (#1659)
    * store `network_summary()` in `pynucastro-info.txt` (#1660)
    * don't interpolate gamma in C++ tabular rates if it is not
      provided (#1663)

  * `NSENetwork` :

    * Table generation is now parallelized (#1667)

  * `PythonNetwork` / `RateCollection` / general network changes :

    * All network Jacobians now include screening derivs with respect
      to composition (#1616)
    * `PythonNetwork` now uses a `rates[]` array in `RateEval` (#1639)
    * store `log_scor` in `RateEval` in `PythonNetwork` (#1658)
    * some cleaning of `StarLibRate` and better plotting (#1677)

  * `Library` :

    * add a method to plot current tabulated weak rate coverage
      (#1674)

  * `ApproximateRate` / `ModifiedRate` / `BranchedRate` / `BetaLimitedRate` :

    * `ModifiedRate`: propagate more function arguments from
      `original_rate` (#1644)
    * fix derivative in C++ `Yp_pa` approximation (#1665)

  * general rate changes:

    * make `_rate_name_to_nuc` more flexible (#1647)
    * sync `ReacLibRate.plot()` and `TemperatureTabularRate.plot()`
      (#1661)
    * allow `TabularWeakRate` to be evaluated outside of table range
      (#1676)

  * nuclei / screening / partition functions:

    * setup `Composition` from dictionaries (#1626)
    * preserve nuclei in the order they're input in `bin_as` (#1651)
    * add a Segre chart plot (#1673)
    * define expected behavior for NSE protons in
      `Composition.bin_as()` (#1678)

  * git / project infrastructure:

    * also build website / docs when we push a tag (#1636)
    * test only latest 2 versions of python on linux and 1 on Mac
      (#1648)
    * only build the docs test if something in `docs/*` changes
      (#1649)
    * disable some CPU features in CI (#1650)
    * docs / linkcheck don't need `fetch-depth: 0` (#1664)
    * fix issues from pylint update (#1671)

  * documentation:

    * add URL to latest citation (#1652)
    * add author info to docs (#1662)
    * update comparison plot in `alternate_rates` doc (#1675)
    * fix a type reference (#1680)

  * testing:

  * helper functionality:

    * add python `autodiff` module (#1633, #1653)
    * add `network_type="nse"` to `network_helper` (#1657)

## 3.2.0

  * `AmrexAstroCxxNetwork` / `SimpleCxxNetwork` / `FortranNetwork` /
    `BaseCxxNetwork` :

    * create a function to get C++ rate function args (#1522)
    * remove unneeded template params + simplify screening (#1523)
    * `TabularWeakRate` now creates a separate rate-filling function
      for each rate (#1525)
    * fix tabular weak rate interpolation of rate derivative (#1528)
    * all C++ rate functions now fill `rate_eval` directly (#1529)
    * add denu/dT & denu/dY weak rate terms to the Jacobian (#1535)
    * switch `tabular_evaluate` to use a struct for results (#1540)
    * remove unneeded `do_T_derivatives` template parameter (#1582)
    * fix compiler warnings in C++ code (#1588, #1589)
    * save a few divides in the partition function interp (#1604)

  * `NSENetwork` :

    * do not evaluate ydots for strong rates (#1635)

  * `PythonNetwork` / `RateCollection` / general network changes :

    * add composition derivating internal to (nn,γ) to Jacobian
      (#1537)
    * add weak rate ∂/∂Y_e contribution to the Jacobian (#1539, #1601)
    * fix `remove_nuclei` for inert nucleus (#1551)
    * `RateCollection.validate` should fail if we find missing rates
      (#1552)
    * fix potential Inf in `RateCollection.gridplot` aspect ratio
      (#1553)
    * fix `find_reverse` / `get_rate_pairs` for nuclei with same mass
      number (#1554)
    * add checks on input composition ordering to `integrate_network`
      (#1559)
    * `NetworkSolution` now stores its own copy of `unique_nuclei`
      (#1560)
    * fix stopping condition in `integrate_network` (#1565)
    * add `NetworkSolution.comp_at` (#1578)
    * fix def for `ye()` in exported networks (#1581)
    * automate the construction of python rate function arguments
      (#1583, #1623)
    * fix NetworkSolution.X_at when a numpy scalar array is passed
      (#1590)
    * fix mismatch in `NSENetwork` description of
      `comp_reduced_function` (#1611)
    * evaluate rates in topologically-sorted order (#1621)

  * `Library` :

    * fix `Library.write_to_file` argument (#1573)
    * return empty `Library` if no forward rates found via
      `forward_for_detailed_balance` (#1574)
    * fix `Library.remove_rate` when an `id` is passed in (#1575)

  * `ApproximateRate` / `ModifiedRate` / `BranchedRate` / `BetaLimitedRate` :

     * add a β-limited rate class, `BetaLimitedRate` (#1508)

  * general rate changes:

    * make `_classify_hidden_rate` more robust (#1514)
    * add `rate_eval_needs_{tfactors,temp}` to rate classes (#1521)
    * remove `Rate.modify_products` (#1533)
    * fix dr/dT for `ReacLibRate` and `DerivedRate` if rate is floored
      (#1542)
    * change `ReacLibRate.__eq__` to first use super-class (#1564)
    * add `threshold=sys.maxsize` to `np.array2string` for table
      writing (#1566)
    * fix subtraction of `Library` objects (#1608)
    * address divide by zero in `get_rate_exponent` + move to `Rate`
      (#1610)
    * fix `ReacLibRate` `__eq__` (#1613)
    * make rate hash consistent with `__eq__` (#1614)

  * nuclei / screening / partition functions:

    * simplify how we construct the screening pair set (#1536)

  * EOS:

    * fix Ye for fully-ionized ideal gas (#1599)
    * fix printing of `FermiIntegral` when derivatives are not
      computed (#1600)
    * fix EOS degeneracy parameter bounds w/ positrons (#1605)
    * fix `StellarEOS` with `electrons_are_degenerate=False` (#1606)
    * fox `ElectronEOS` when `compute_derivs=False` (#1607)

  * git / project infrastructure:

    * add python 3.15 CI testing (#1541)
    * split linkcheck off into its own action (#1545)
    * add concurrency group to pytest-random CI (#1585)
    * add first-interaction workflow (#1632)

  * documentation:

    * fix inaccuracies / typos in rate dev docs (#1576)
    * add developer docs explaining the Jacobian (#1543)
    * explain `rate_eval_needs_*` attributes in the docs (#1618)
    * update citation for 3.0 (#1627)

  * testing:

    * add Jacobian testing to `NetworkCompare` + streamline the
      interface (#1519)

  * helper functionality:

    * add a function to do a topological sort of rates (#1530)
    * more `mesa_reader` fixes to catch different name variations
      (#1625)
    * add basic forward-mode autodiff support (#1628)

## 3.1.0

  * `AmrexAstroCxxNetwork` / `SimpleCxxNetwork` / `FortranNetwork` /
    `BaseCxxNetwork` :

    * move rate evals into namespaces (#1459, #1500)
    * silence unused vars (#1487)
    * evaluate the rates in the same order as `PythonNetwork` (#1497)
    * sync the rate headers in `SimpleCxxNetwork` with
      `AmrexAstroCxxNetwork` (#1499)
    * optimize C++ tabular rate interpolation (#1516)
    * some cleaning of duplicate code in `base_cxx_network.py` (#1518)
    * fix the size of the int used for `StarLibRate` random numbers in
      C++ (#1524)

  * `PythonNetwork` / `RateCollection` :

    * address the case where a nucleus is both a reactant and a
      product (#959)
    * add `stopping_condition` to `integrate_network` (#1474)
    * cache the Numpy-compiled network (#1475, #1481)
    * sync `RateCollection.get_rate_by_name` with the `Library`
      version (#1488)
    * remove an outdated comment on working with `ModifiedRatres` (#1496)
    * simplify `make_ap_pg_approx` (#1498)
    * add `add_inert_nucleus` to `RateCollection` (#1501)
    * simplify the loop over rates that writes out functions (#1513)

  * `ApproximateRate` / `ModifiedRate` :

    * move and rename `create_double_neutron_capture` (#1458)
    * allow `ModifiedRate` to set `rate_source` (#1470)
    * sync up the interfaces of the aprox-family rate helpers (#1472)

  * general rate changes:

    * make `Rate.fname` more descriptive (#1463)
    * add `not_in_ydot_term` functionality (#1467)
    * `__eq__` now also compares `weak_type` (#1473)

  * git / project infrastructure:

    * add `pytest-random` test (#1300, #1477)
    * update ruff config (#1456)
    * add an `AGENTS.md` (#1504)

  * documentation:

    * create MESA's `basic.net` (#1452)
    * remove `.nojekyll` on `main` branch (#1457)
    * add `BranchedRate` to the docs intro (#1460)
    * add missing network compare test to testing docs (#1464)
    * improve `Rate` developer documentation (#1479)
    * fix function display in `BranchedRate` notebook (#1482)
    * move rate approximations into their own section (#1484)
    * cite some cites rendering (#1486)
    * add a CNO network example (#1489)
    * add an example of working with MESA data (#1490)
    * add an example on finding the most probable path between
      nuclei (#1492)
    * add developer documentation on networks (#1495)
    * fix some docs typos (#1503)
    * don't link check on ADS (#1507)
    * add an example of C-burning products (#1509)

  * testing:

    * add energy to `network_compare` (#1465)

  * helper functionality:

    * allow `network_helper` to take ranges of nuclei (#1483)
    * create the `common_networks` module (#1485)
    * `MesaModel` now has `num_zones` property and an `__iter__`
      method (#1506)

## 3.0.0

  * `AmrexAstroCxxNetwork` :

    * add `#define STARLIB` (#1428)
    * fix datatype for `rate_pair_data` (#1411)

  * `ApproximateRate` :

    * remove use of `identical_particle_factor` for double-n capture
      (#1421)

  * `PythonNetwork` / `RateCollection` :

    * fix check on `ModifiedRate.original_rate` (#1449)
    * add customization to `plot_evolution` (#1439)
    * update `get_nuclei_latex_string` to group nuclei (#1417)
    * add `curved_edge_radius` option to `plot` (#1413)
    * fix `Z_range` / `N_range` for `rotated=True` (#1412)
    * add weak-rate energy contributions to integration (#1440)
    * add edge label size separate from node font size (#1455)
    * remove the `Rate.modified` attribute (#1447)

  * `NSENetwork` :

    * use runtime tol for checking residual (#1420)

  * general rate changes:

    * add `ThermoState` class (#1436)
    * add deprecation warning for `Rate.modify_products` (#1434)
    * rename `TabularRate` -> `TabularWeakRate` (#1431)
    * remove individual ReacLib rate files (#1432)
    * rename `library/` to `data/` (#1430)
    * extend `eliminate_duplicate_rates()` to deal with ReacLib
      duplicates (#1426)
    * add more rates to `full_library` (#1423)
    * added `BranchedRate` (#1448)

  * nuclei / screening / partition functions:

    * simplify the screening pair check on `ApproximateRate` (#1451)
    * rename `LoddersComposition` -> `SolarComposition` (#1416)

  * git / project infrastructure:

    * modernize github actions (#1441)
    * bump `setup-python` from 6 to 7 (#1425)

  * documentation:

    * clean-up Sphinx `conf.py` and update dependencies (#1442)
    * fix a broken link (#1443)
    * add `ModifiedRate` and `StarLibLibrary` to main pynucastro
      docstring (#1438)
    * fix the sensitivity example (#1437)
    * add missing density weighting to intro docs dYdt (#1424)
    * fix navbar issue in `pydata-sphinx-theme` (#1427)

  * neutrino cooling:

    * add label to colorbar in neutrino cooling plot (#1422)

  * helper functionality:

    * update the MESA interfaces to be a class and better parse
      composition (#1418)

## 2.12.0

  * `AmrexAstroCxxNetwork` :

    * Scope screening into its own block (#1390)
    * Generalize `get_ydot_weak` to all weak rates (#1388)
    * ROCm/HIP does not like managed inline data (#1387)
    * Fix undefined behavior in interpolating right on the upper
      boundary of data (#1382)

  * `SimpleCxxNetwork` / `FortranNetwork` / `BaseCxxNetwork` :

    * Add helper functions to `fill_rates` and
      `compute_screening_factors` (#1386)

  * `PythonNetwork` / `RateCollection` :

    * integration now supports self-heating (#1378) including with
      thermal neutrino loses (#1402)
    * fix broadcast in `NetworkSolution` (#1392, #1399)
    * allow resampling of StarLib rates within the network (#1393)
    * allow `integrate_network` to take a `Composition` object (#1398)

  * `Library` :

     * update `eliminate_duplicates` to support `StarLibRate` (#1401)

  * general rate changes:

    * we now use PCHIP interpolation + linear extrapolation for
      StarLib rates (#1391)
    * Remove placeholder rate data for StarLib (#1384)

  * nuclei / screening / partition functions:

    * `Composition` with `init="solar"` now uses the Lodders solar
       composition.  Also added `init="lightest"` (#1409)

  * git / project infrastructure:

    * update to checkout 7 (#1404)

  * documentation:

    * fix spelling (#1400)

  * testing:

    * make pytest fixtures as `@classmethod` for pytest 9.1.0
      compatibility (#1397)

  * helper functionality:

    * update `yt_utils` to recognize neutrons (#1403)

## 2.11.0

  * `PythonNetwork` / `RateCollection` :

    * assign colors better in `plot_evolution` (#1355, #1379)
    * rename `isNSECompatible` -> `is_NSE_compatible` (#1357)
    * change default for `hide_xp` and `hide_xalpha` (#1361)
    * add a method `find_stiffest_rate` (#1363)
    * `RateCollection.validate` now returns a dict of missing rates +
      includes some additional checks (#1366)
    * enforce integer tick values for `RateCollection.plot` (#1383)

  * general rate changes:

    * fix rate plot to use LaTeX for <> (#1365)
    * move the full rate evaluation into `Rate` (#1367)
    * reorganize `_set_rhs_properties` (#1368)
    * clean up the deBoer rate class (#1371)
    * update `DerivedRate` to work with C++ `StarLibRate` (#1381)

  * nuclei / screening / partition functions:

    * `Composition` : add `get_array` and `get_molar_array` methods
      (#1354)

  * documentation:

    * update the StarLib example to use the new integration (#1359)
    * fix typos (#1362)
    * update the double-n capture docs to use the new integration
      (#1364)
    * update the comparing networks test docs (#1372)
    * add some missing modules to the rate module docstring (#1373)
    * add documentation on adding new rates from papers (#1374)
    * fix API doc rendering (#1375)
    * use `get_molar_array` for `Y0` when integrating (#1377)

  * helper functionality:

    * `network_helper` : if `verbose=False`, then suppress linking nuclei
      warnings (#1358)
    * add `main_library` to `network_helper` (#1360)

## 2.10.0

  * `AmrexAstroCxxNetwork` :

    * use C++20 and do some optimizations (#1224)
    * separate derived rates into their own header (#1227)
    * remove unused functions (#1229)
    * fix whitespace formatting (#1235)
    * set `PYNUCASTRO_NETWORK=TRUE` at compile time (#1236)
    * template the spin function (#1239, #1240)
    * work on "T9" directly (#1241)
    * switch partition function data to inline (#1243)
    * update the contents of the array to filter out unneeded rates
      (#1244)
    * inline the tabular rate data (#1245)
    * use an `enum` for `NSE_INDEX` (#1254)
    * eliminate a copy of the rates in the weak ydot eval (#1283)
    * split the header files up (#1343)

  * `ApproximateRate` :

    * reorganize the constructor to make it easier to add other
      approximations (#1329)
    * add C+C, C+O, O+O approximate rates (#1328)

  * `SimpleCxxNetwork` / `FortranNetwork` / `BaseCxxNetwork` :

    * add a `partition_function.H` stub (#1226)
    * group log(screening) and log(rate) together before the
      exp (#1259)
    * support partition functions and `DerivedRate` (#1324)
    * tabulated weak rates (via `TabularRate`) (#1332)
    * cleaning / reorg of headers (#1246, #1331, #1345)

  * `PythonNetwork` / `RateCollection` :

    * group log(rate) and log(screening) before doing exp() in
      `PythonNetwork` (#1257)
    * add a method to pre-determine network NSE compatibility (#1276,
      #1280)
    * add a method to integrate the network (#1279)
    * store the weak rate tables directly in the module (#1282)
    * add `NetworkSolution` to manage working with integration solutions
      (#1288, #1352, #1353)
    * Move the baryon conservation check to `_set_print_representation`.
      This will catch more issues. (#1295)
    * When we make a network, make a copy of the rates + implement a
      custom `__copy__` function to `Rate` (#1307)
    * simplify the construction of `unique_nuclei` (#1309)
    * Network plots now work if ``show_small_ydot=True`` even if
      no rates are above the threshold. (#1341)

  * general rate changes:

    * have `TemperatureTabularRate` work in natural log space (#1228)
    * allow `TemperatureTabularRate` to extrapolate (#1233)
    * updated `ModifiedRate` to correctly handle screening nuclei
      (#1255)
    * add support for StarLib rates (#1258, #1273, #1277, #1281, #1287,
      #1289, #1293, #1294, #1303, #1318, #1327), including C++ output
      (#1321)
    * standardize `weak_type` to work across rate types (#1265)
    * add URLs to the rate source properties CSV file (#1266)
    * clean-up `ReacLibRate` (#1267)
    * `ReacLibRate` unit test additions (#1268)
    * clean-up `TabularRate` (#1278)
    * Rate names no longer include the ``_removed`` label on output
      (#1340)
    * do log term addition for deriving from `TemperatureTabularRate`
      (#1230)

  * nuclei / screening / partition functions:

    * store partition function data in log space and temperature in T9
      (#1231)
    * add `neut` as an alias for neutrons (#1253)
    * add a general N-body screening prescription (#1260)
    * some optimizations of the `nucleus` module (#1297)
    * move `Composition` to its own module under `nucdata` (#1316)

  * testing:

    * add C++ `TemperatureTabularRate` unit tests (#1225)
    * sync CI benchmarks due to AMReX-Astro Microphysics changes (#1234,
      #1238, #1248, #1256)
    * add a CUDA C++ compilation test (#1250)
    * add a HIP C++ compilation test (#1251)
    * drop python 3.11 testing (#1252)
    * update CPU dispatch features in unit tests for numpy 2.4.x (#1263)
    * bump actions (#1270)
    * pytest suite optimizations (#1299, #1308)
    * mutability fixes (#1304)
    * reorganize the rate unit tests (#1306)
    * eliminate duplicate temporary dir names (#1311)
    * run tests in parallel (#1312)
    * reorganize the network unit tests (#1319, #1322)
    * use concurrency groups (#1320)
    * add a new helper class, `NetworkCompare` that allows for testing
      of python and C++ network results in a single unit test (#1291,
      #1302, #1315, #1326)
    * update / add to some of the comparison tests (#1313)
    * split up pip requirements to speed up CI setup (#1330)

  * git / project infrastructure:

    * add a pull request template (#1264)
    * update Zenodo authors (#1272)

  * documentation:

    * add a temperature evolution integration example (#1223)
    * fix some sphinx API doc warning (#1237)
    * update the derived rates documentation (#1247)
    * update docs theme (#1261)
    * copyright (#1274)
    * fix typos (#1284, #1286)
    * linkcheck ignores (#1292)
    * remove unused examples (#1310)
    * document parallel unit tests (#1314)
    * intro overview (#1317)
    * more network exporting descriptions (#1344)

  * EOS:

    * Optimizations of the Fermi integrals (#1298)

  * helper functionality:

    * A simple interface for working with MESA data was added (#1342)
    * Fix an issue in `network_helper` if there are no reverse rates
      (#1323)

## 2.9.0

  * complete a stellar EOS with ideal gas and radiation (#1201)

  * `AmrexAstroCxxNetwork` : check weak label in `ydot_weak` (#1216)

  * change how `DerivedRate` works so it can apply to any strong rate
    (#1207, #1217)

  * pin nbclient to fix doc build issues (#1214, #1220)

  * standardize `Rate.fname` and `Rate.id` (#1209)

  * optimize `AmrexAstroCxxNetwork` `ener_gener_rate` (#1210) and use
    `exp10` for performance (#1215)

  * remove `Rate.cname` and change `Rate.fname` to be more descriptive
    (#1206)

  * add a `TemperatureTabularRate` that works with (T, N_A<σv>) pairs
    (#1175, #1191)

  * update CI to python 3.14 (#1089, #1205)

  * clean up the `EOSState` classes (#1200)

  * update Zenodo authors (#1204)

  * add a `full_library` that contains all the rates in pynucastro
    (#1193)

  * add a unit test on rate IDs (#1199)

  * add a solar composition from Lodders et al. 2020 (#1187)

  * remove `Rate.chapter` outside of `ReacLibRate` (#1203)

  * make tabular rates distinguishable (#1196)

  * remove `libfile` from the `Library` class -- it only makes sense
    for `ReacLibLibrary` (#1185)

  * docstring updates (#1198, #1208)

  * remove `list_known_rates` -- it only works for single rate files
    (#1192)

  * centralize the AMReX C++ interpolation routines (#1190)

  * AMReX C++ networks optimizations: use the smallest int type for
    `rate_indices` (#1189), eliminate multiple logs in the table rate
    eval (#1180), remove unneeded parameters (#1183), cache partition
    function indices and only compute partition function if it is > 1
    (#1165, #1167), optimize table lookup for weak rates (#1164)

  * Add `SECURITY.md` (#1188)

  * `network_helper` updates: add `with_reverse` (#1168), add
    `inert_nuclei` support (#1184)

  * update CI actions (#1181, #1212)

  * update CI benchmarks to reflect AMReX-Astro Microphysics changes
    (#1179, #1222)

  * add more screening test coverage (#1172)

  * docs / API link updates (#1170, #1174, #1218, #1221)

  * add Windows CI test (#1163, #1177)

  * disable CPU features when regenerating nets in CI comparisons (#1173)

  * add the ability to plot partition functions (#1166)

## 2.8.0

  * update CI artifact action version (#1160)

  * update zenodo authors (#1155)

  * some optimization of `AmrexAstroCxxNetwork` C++ code (#1150)

  * allow `NSENetwork` and `DerivedRate` control over spin reliability
    (#1118)

  * add an error if `ydot_cutoff_value` is too high (#1154)

  * DRGEP reduction now supports screening (#1148)

  * symmetric screening support (using the same screening factor for
    forward and reverse rate) has been removed (#1147, #1158)

  * add the ability to convert a network into a different type (#1140)

  * add the ability to plot the net rate (forward - reverse) (#1135)

  * screening when evaluating rates in python is now handled by the
    `Rate` class instead of the `RateCollection` class.  This fixes an
    issue where `ApproximateRate` child rates were not being screened
    (C++ and `PythonNetwork` were unaffected). (#1144)

  * fix pylint 4.0 compatibility (#1138)

  * `network_helper` now takes a `verbose` flag (#1134)

  * numerous redundant examples (from the `examples/` directory)
    were removed (#1131)

  * He burning example has been updated (#1129, #1139)

  * `RateCollection.plot` can now use screening and take a
    matplotlib `GridSpec` that defines the axes (instead of
    creating them internally. (#1126)

  * `RateCollection` now takes a `verbose` option, and most
    informational prints are disabled by default (#1130)

  * Fix LaTeX rate rendering (#1128)

  * fix a mutability issue in `Library` addition (#1112)

  * add a method to `Library` to eliminate duplicate rates (#1111)

  * load all nuclear spins by default, even those that are
    "unreliable" (#1115)

  * fix a CI issue on `DerivedRate` (#1124)

  * for `ReacLibRate`, use `r.derived_from_inverse` instead of
    `r.reverse` (#938)

  * an electron-positron EOS was added.  This directly integrates the
    Fermi-Dirac integrals and constructs n, p, and e. (#1076)

  * `NumpyNetwork` has been removed -- it did not give much of a
    performance boost (#1109)

  * MPI utils have been moved from `reduction/` to a higher-level
    for reuse (#1104)

  * Clean-up of the reduction code and new example documentation
    (#1098, #1103)

  * update links docs CI block list (#1113)

  * `Composition` can now zero out short-lived species (#1107)

  * Weak rates from Pruet & Fuller for A = 65 to 80 have been added
    (#1091, #1093)

  * `RateFilter` can now filter on an endpoint (#1106)

  * The `write_to_file` method has been moved from `Library` to
    `ReacLibLibrary` since it only works with those rates. (#1105)

  * A bounds issue has been fixed in the partition function C++ code
    (#1100, #1159)

  * CI fixes due to python or Microphysics library changes (#1086,
    #1092, #1094, #1099, #1102)

  * added an adaptived-difference method for differencing (#1075)

  * `AmrexAstroCxxNetwork` templates now use the new neutrino cooling
    method (#1069)

  * Binding energy example has been updated with a better example
    (#1087)

  * Doc and API docstring improvements (#1079, #1082, #1083, #1084,
    #1116, #1117, #1127, #1132, #1139, #1141, #1143, #1146, #1149,
    #1152, #1157)

  * `pyproject.toml` updated with license info (#1081)

  * `plot_network_chart` now uses a `GridSpec` for a better layout
    (#1060)


## 2.7.1

  * fix a numba import for conda-forge (#1078)

## 2.7.0

  * add a `color_nodes_by_abundance` option to `RateCollection.plot()`
    (#1058)

  * Sort the edges before drawing network plots (#1045)

  * Include the pynucastro version information in
    `AmrexAstroCxxNetwork` output (#1028)

  * Updated `README.md` (#1065)

  * Improved error messages for `DerivedRate` (#1064)

  * Removed `setup.py` and `setup.cfg` (#1056)

  * Added pydocstyle CI (#1052)

  * Make library warnings more informative (#1049)

  * add a class that computes the Fermi-Dirac integrals (#1039, #1040,
    #1041, #1046, #1047, #1057, #1068, #1070)

  * added a new `network_helper` function to make simple networks
    more easily (#1025)

  * fix some Sphinx issues (#1017, #1024)

  * `AmrexAstroCxxNetwork` C++ cleaning and syncing with Microphysics
    (#993, #1003, #1009, #1010, #1020, #1022, #1036, #1038)

  * update CI due to Microphysics changes (#1021, #1023, #1029, #1050)

  * `DerivedRate` now works on a `ModifiedRate` (#1011, #1012).

  * `DerivedRate` is now consistent with NSE to machine precision
    (#1007)

  * `get_nuclei_in_range` is now more flexible in inputs (#1004)

  * The weak rates from Oda et al. have been added (#1005)

  * Creating a `Nucleus` now works with strings of the form "56ni",
    and also fixes some regex issues (#998, #1016)

  * A new method for evaluating the stiffness in a network was added
    (#1006, #1008)

  * docstring updates (#978, #989, #994, #1042, #1067)

  * a new method for exporting a NetworkX graph from a network was
    added (#990, #991)

  * general documentation fixes and API links (#980, #982, #984, #985,
    #987, #988, #1026, #1030, #1031, #1032, #1033, #1034, #1044,
    #1061, #1062, #1063, #1071, #1072, #1073, #1074)

  * add CI testing on MacOS (#1035)

## 2.6.0

  * Added a `summary()` method to `RateCollection` that gives details
    about the number of rates and nuclei (#954)

  * Added a new `ModifiedRate` class that allows for altering
    reactants, products, and stoichiometry while using an existing
    underlying rate (#950)

  * Drop requirement for `sphinx_rtd_theme` (#969)

  * `SimpleCxxNetwork` now stores and computes Y_e so it can work with
    weak rates (#965), and it also can take commandline arguments for
    rho and T (#970)

  * Fix `README.md` logo for PyPI (#973)

  * Add a new `BaryonConservationError` exception to `Rate` that
    ensures a rate is balanced with respect to baryons. (#975)

  * Added a new CI test that directly compares a `PythonNetwork` and
    `SimpleCxxNetwork`  evaluation of dY/dt (#964)

  * `SimpleCxxNetwork` now allows for screening to be disabled
    (compile with `DISABLE_SCREENING=TRUE`).  It also prints more
    precision in the test (#963)

  * Node colors in the `RateCollection` `plot()` can now be customized
    (#962)

  * Some helper functions for working with yt datasets have been added
    (#961)

  * update to the latest ReacLib database (#917)

  * don't use `std::pow` in constexpr in a `SimpleCxxNetwork` as that is
    C++23 and not yet widely supported.  (#953)

  * allow the nodes in a network plot to have custom names (#946)

  * create a `Nucleus` `.summary()` method to display the information
    we know about a nucleus. (#949)

  * allow rates to support their own stoichiometry, instead of simply
    relying on the number of nuclei in the reactants or products
    list. (#947, #952)

  * Added a new network method, `get_hidden_rates()` that returns the
    rates that are not explicitly linked in the network but instead
    are used internally by `ApproximateRate` rates. (#943)

  * Clean up `Library` (#932)

  * Fix the binding energy notebook example -- we don't want to show
    negative binding energies (#939)

  * `TabularLibrary()` now takes a keyword argument `ordering` that
    can specify which sources to use and the order to read
    them. (#922)

  * Docstring updates (#892, #899, #926, #927, #928, #931, #933, #934,
    #935, #937, #956, #957, #960, #966, #967, #972, #977) and more API
    coverage (#929) and reorganization of the API docs (#955)

  * New codespell github action (#930)

  * mailmap updates (#924)

  * Add ruff settings to `pyproject.toml` (#923)

  * Added the Fuller, Fowler, & Newman weak rates (#910)

  * Updated the colors used for `RateCollection` plots (#921)

  * Added the ability to show a legend on a `RateCollection` network
    plot (#817, #942)

  * Documentation updates (#901, #902, #907, #913, #919, #920) and
    fixes (#941, #976)

  * `PythonNetwork` now pairs the forward and reverse rates when
    summing the ydot term, mirroring what we do in C++ (#784)

  * Highlighting of edges now uses better colors in `RateCollection`
    network plots (#904)

  * `AmrexAstroCxxNetwork` code cleaning (#909)

  * `DerivedRate` now sets `reverse=True` (#915)

  * Weak rate tables have been renamed to include the source in the
    filename (#912)

  * CI fixes (#905, #906)

  * `RateCoillection` class cleaning (#900)

## 2.5.0

  * fix the zenodo authors (#898) and automate the zenodo bibtex in
    the docs (#880)

  * codespell fixes (#897)

  * `AmrexAstroCxxNetwork` now ifdefs out neutrinos (#884)

  * officially support python 3.13 (#860)

  * update package requirements (#896)

  * Implement Debye-Huckel screening (#870)

  * Fix a CODATA constants inconsistency between Nubase and SciPy
    (#877) and compatibility with SciPy < 1.15.0 (#889)

  * Address a new warning in matplotlib 3.10.0 (#879, #885)

  * Bump up jinja2 version (#871)

  * Added the ability to approximate A(n,gamma)X(n,gamma)B into an
    effective rate A(nn,gamma)B (#818)

  * `SimpleCxxNetwork` now includes electron screening using the
    prescription in Chugunov 2007 (#844)

  * added "NSE protons" that evaluate the same as a proton but can be
    used to decouple light and heavy reactions (#853, #854, #862, #863)

  * `modify_products` was moved to the base `Rate` class all rate classes
    can use it (#851)

  * Fix an issue with AMD HIP/ROCm memory access on the GPU in the
    partition functions (#859)

  * A `FortranNetwork` is now available that provides a wrapper around
    `SimpleCxxNetwork` with Fortran interfaces. (#841, #847)

  * `Nucleus` objects can now be added and subtracted (#835)

  * Fix a compiler issue with `SimpleCxxNetwork` and ReacLib weak rates
    (#846)

  * Documentation improvements (#782, #831, #832, #843, #848, #852,
    #855, #858, #861, #864, #866, #867, #874, #881, #887, #888),
    including new examples (#783, #800, #826) and build enhancements
    (#893)

  * Clean-up unused class data in `SimpleCxxNetwork` (#845)

  * Clean up the `rate` module by separating it into submodules (#840, #842)

  * Add the ability to label edges in network plots (#837)

  * Clean-up the `make_ap_pg_approx` code (#830, #850)

  * `PartitionFunction.eval` now returns a python float instead of a
    numpy float (#839)

  * Rates now store their source from publications (#822, #834)

  * Change some methods to properties in `Composition`, `Library`, and
    `Rate` (#829)

  * `PythonNetwork` rates now can take rho and Y. (#828)

  * CI fixes and updates (#827, #890)

  * Child rates in `ApproximateRate` are now stored as a dictionary
    (#824) + additional cleaning (#812)

  * Allow the identical particle factor in `Rate` to be disabled (#821)

  * `Rate.eval()` now take rho and comp (#820)

  * Update Zenodo authors (#815)

  * Use python's `pathlib.Path` throughout (#811)

  * `Nucleus` now stores the halflife (#801)

## 2.4.0

  * expanded documentation on exporting networks (#805) and physical
    constants (#793)

  * some doc test fixes (#806, #807, #809)

  * expanded unit testing (#802)

  * update pylint disabled features (#794)

  * dropped support for python 3.9 (#787)

  * we now compute the Q value for rates from masses instead of
    binding energies if it is not available (#797)

  * updated the nuclear properties to all be based on Nubase 2020,
    with the mass excesses being the primary quantity used and binding
    energies now derived from the mass excesses. (#788, #792, #796)

  * added a `get_all_nuclei()` method that returns every nucleus for
    which we have a mass (#798)

  * removed unused scripts in the nucdata module (#789)

  * fixed the labels for trace nuclei in a `Composition` pie chart
    (#781)

## 2.3.0

  * added a warning if we use the ReacLib n decay rate (#778)

  * doc updates, including an example of dealing with duplicate rates
    (#777), new theme (#775), axis label fixes (#774), some examples
    of nuclear astrophysics concepts (#762, #766)

  * fix the limits for `TabularRate` plots (#779)

  * created a new `alternate_rates` module and added the de Boer et
    al. 2017 C12(a,g)O16 rate (#769)

  * the minimum version of python supported is now 3.8 (#768)

  * some test fixes (#755, #757, #760, #763)

  * C++ autodiff changes / cleanups (#752, #759)

  * `AmrexAstroCxxNetwork` now create a ydot_weak function that
    evaluates the weak rate contributions to compute dYe/dt (#739)

## 2.2.1

  * numpy 2.0 support added (#748)

  * new logo! (#744, #746)

  * pynucastro can now be installed by conda (#741, #743)

  * minor test fixes (#729, #735, #740, #745)

  * doc fixes (#737)

  * pylint fixes (#733)

  * `Composition` now allows for direct key-value indexing (#731),
    and has a new `set_random()` method (#728)

  * The `screen5` screening routine has been added (#730)

  * C++ partition function interpolation is now cached (#726)

## 2.2.0

  * Switch to using `math.fsum()` instead of `sum()` for better python
    3.12 compatibility (#720)

  * Some modernization of the AMReX-Astro C++ code output (#709, #714,
    #717)

  * Documentation improvements, including references and contributing
    instructions, and NSE table (#669, #679, #695, #697, #706, #707)

  * Clean-up up some plot interfaces to always take rho, T, comp in
    that order (#693)

  * Performance improvements (#680, #685, #692)

  * A new `constants` module was added to provide fundamental constants
    (#688)

  * A new `NumpyNetwork` was added for use with the rate reduction
    algorithm (#684)

  * Neutrino cooling routines based on Itoh et al. 1996 were added
    (#628)

  * A new method for generating an NSE table was added (#676)

  * A new `NSENetwork` class was added for dealing with NSE (#675)

  * Moved some screening utilities out of `RateCollection` (#666)

  * A `PythonNetwork` now write out a function to compute the energy
    release (#640)

## 2.1.1

  * `RateCollection.evaluate_energy_generation()` can now return the
    neutrino losses from weak rates separately. (#665)

  * `AmrexAstroCxxNetwork` now capitalizes the species names to be
    consistent with other AMReX-Astro Microphysics networks (#652)

  * The pynucastro project configuration was updated and reorganized
    to `pyproject.toml` (#657, #660, #661)

  * `Library.get_rate_by_name` no longer returns None if one of
    the input rate names is not found (#659)

  * A C++ indexing error at the boundary of a weak rate table was
    fixed. (#654)

  * The C++ `AmrexAstroCxxNetwork` for evaluating weak rate neutrino
    losses was cleaned up to fix a bounds error (#655)

  * We now explicitly check in the C++ code if a weak rate table
    if found and contains data (#654)

  * a `RateCollection` now enforces that there are no duplicate rates.  A
    `find_duplicate_links()` method has been added to `Library` to allow
    one to construct a `Library` without duplicates and then create a
    `RateCollection` or other network from that. (#651)

  * Some documentation updates (#643, #650)

  * The positron rates in the Langanke weak rate tables have been
    merged with the corresponding electron rates and the n <-> p rate
    was added (#648)

  * The `Composition.bin_as()` method now takes a list of nuclei
    to exclude from being binned into (#642)

  * `RateCollection.evaluate_ydots()` now can take a filter to
    only evaluate a subset of the rates. (#641)

## 2.1.0

  * add `eval_zbar()` to Composition (#632)

  * fix `get_rate_by_name` to work with "pp" reactions (#632)

  * created a method to reduce a `Composition` from one set
    of nuclei to another based on the nuclei masses and
    charge number (#625)

  * switch `AmrexAstroCxxNetwork` to do bilinear interpolation
    in terms of log(T) and log(rhoY) (#592, #611)

  * tabular rates in python now do linear interpolation (#602)

  * added an example of creating a custom rate (#615)

  * Rate now calls `_set_q()` to set the Q value if it is not
    passed in (#617)

  * added a `TableInterpolator` that works both for interactive
    python and `PythonNetwork` (#612, 610, 609)

  * added a `RateCollection` method to find duplicate links (#601)

  * python networks with tabular rates now copy the table files (#605)

  * added a `get_nuclei_in_range` method to return a range of
    nuclei (#593)

  * we now do a binary search in the C++ partition function
    interpolation (#581)

  * added a simple C++ network (`SimpleCxxNetwork`) (#591, #585)

  * added the weak rates from Langanke 2001 (#536)

  * cleaned up partition functions in C++ (#578, 573, 569, 565)

  * converted the Suzuki tabular rates to be in terms of log (#550)

  * fixed a bounds issue in C++ table interpolation (#566)

  * eliminated a variable length array in the C++ table interpolation
    (#567)

  * added rate indices to the C++ networks (#563)

  * added a network reduction algorithm (#529, #528, #527, #526, #525,
    #523)

  * added a molar fraction method to `Composition` (#546)

  * added examples of interfacing with Julia (#539)

  * added a code of conduct (#504)

  * added gamma heating to tabular weak rates (#502)

## 2.0.3

  * add functions to numerically evaluate the Jacobian (#467)

  * Fix C++ compilation with partition functions and approximate
    rates and derived rates (#407, #494)

  * The Explorer class now takes all of the options as
    `RateCollection.plot()` (#496)

  * Rates edges can be highlighted via a user-defined function in the
    `RateCollection` plot (#486)

  * All of the plot routines in `RateCollection` now return a
    matplotlib `Figure` object (#490)

  * add `get_rate_by_nuclei` and `add_rate` to `Library()` (#484)

  * `RateCollection.remove_rates()` can now act on a single rate and a
    new method, `add_rates()`, will add a rate directly to the
    collection.

  * Fixed printing of `TabularLibrary` (#479)

  * Documentation updates (#473)

  * added `get_rate_by_name` to `RateCollection` (#468)

  * added tabular rates to `PythonNetwork` (#451)

  * fixed NSE state for network without protons (#463)

## 2.0.2

  * Fix the installation of the C++ templates via `setup.py` (#460)

## 2.0.1

  * Fix some `setup.py` metadata for PyPI (#453)

  * Change how tabular rate tables are stored and read (#450)

  * Support historical ReacLib format (#449)

## 2.0.0

  * Added a method to get a rate by short name: A(x,y)B (#438)

  * Added the option to show rate links hidden by ydot <
    `ydot_cutoff_value` (#436)

  * Added a `TabularLibrary` (#429)

  * Moved `validate` into `RateCollection` (#433)

  * renamed `StarKillerCxxNetwork` to `AmrexAstroCxxNetwork` (#426)

  * Fixed formatting of tabular rate strings (#421)

  * Fixed normalization of colorbar in `grid_plot` (#424)

  * Added the ability to plot neutrino loss for tabular rates (#422)

  * Added support for partition functions in C++ networks (#404)

  * NSE solver now can return chemical potentials (#415)

  * Add spins to NSE calculations (#405)

  * Separate the Coulomb calculation from the NSE screening, make it
    switchable (#398, #380)

  * Fixed `StarKillerCxxNetwork` output directory (#400)

  * Added Potekhin screening (#385)

  * Added screening to python networks (#383)

  * Numba accelerated screening (#373)

  * Fixed C++ approximate rate screening (#384)

  * Added `RateCollection` `remove_rates()` (#368), and allow
    `remove_rates` to operate on dictionary keys (#375)

  * Added NSE solver (#339, #364, #377)

  * added `find_unimportant_rates` method (#367, #369, #374)

  * added spins to partition functions (#371)

  * Split rate up into several classes, including `ReacLibRate` (#362)
    and `TabularRate` (#360)

  * added partition function support to python networks (#358)

  * fixed definition of inverse rate for symmetric screening (#363)

  * Moved `Nucleus` into `nucdata` (#346)

  * Added screening to `RateCollection` (#344)

  * Added approximate rate support to C++ (#333)

  * C++ networks now hardcode the coefficients in a function to
    compute the rates instead of storing a metadata table that is
    read at runtime (#329)


## 1.7.0

  * the `Rate` class now knows how to make its function string in
    python and C++ (#328)

  * C++ networks now have a `std::vector<std::string>` of rate names
    (#326)

  * support for Fortran networks was removed (#324)

  * numerous optimizations (#263, #264, #321, #331)

  * a `DerivedRate` class was added (#272)

  * approximate rate support was added to python networks (#316, #315,
    #313, #271)

  * energy generation was added to python networks (#301)

  * support for inert nuclei was added (#307)

  * the ability to disable rates in C++ networks was added (#304, #290)

  * methods for finding reverse rates were added (#303)

  * a method to find neutrino loss energy from tabulated rates was
    added (#302)

  * the ability to run without Numba was added (#300)

  * weak rate table units in the header were fixed (#297)

  * python nuclei variable indices now begin with 'j' (#296)

  * python implementations of screening were added (#281)

  * the network chart plot was added (#202)

  * a rate filter for the network plot was added (#187)

  * the `Explorer` class was expanded to have more options (#251)

  * the rate plot now returns a matplotlib `Figure` object (#231)

  * added the ability to modify rate products (#252)

  * allow for the edges between nodes to be curved (#257)

  * add a `RatePair` object that groups forward and reverse rates (#212)

  * updated the ReacLib rate library (#248)

  * added nuclear spin tables (#238)

  * added partition function tables (#241, #204)

  * a `Nucleus` now knows its binding energy (#220)

  * many improvements to C++ output (#246, #214, #185, #183)

  * added a diff method to a `Library` (#194)

  * fixed rate sorting so it is more deterministic (#216)

  * added `forward()` and `backward()` methods to `Library` (#207)

  * added a default `ReacLibLibrary` function (#206)

  * added a `validate()` method for a library to find potentially
    important missing rates (#188, #172)

  * added a method to get the number of rates in a library (#173)

  * add a method to remove a rate from a library (#199)

  * libraries are now sorted when printed, with more information
    shown (#195, #168)

  * added a symmetric screening option (#178)

  * a "rotated" plot type for the network structure was added (#161)

  * versioning is now managed by `setuptools_scm` (#158)

## 1.6.0

  * added support for C++ StarKiller / AMReX Microphysics networks
    (#152, #151, #149)

  * centralized sympy code generation and removed common
    subexpression support from network generation (#145)

  * added an example on integrating a python network

## 1.5.0

  * Added `gridplot` function for plotting nuclides on a grid and
    coloring the cells by X, Y, Xdot, Ydot or activity

  * Created a notebook and a script for generating rp-process
    networks. The script allows an arbitrary endpoint to be
    specified.

  * Added a `filter_function` option to `RateFilter` and to the plotting
    functions that allows for filtering rates or nuclei using a
    user-defined Boolean map.

  * Fixed a `write_network` crash if the `RateCollection` contains
    multiple rates with the same name.

  * Deleted unused BLAS and VODE files previously used for the
    standalone Fortran outputs. These have been deprecated in favor
    of the StarKiller Microphysics network output as of v1.3.0.

  * fixed screening for the 3-alpha rate

## 1.4.1

  * Improvements for locating rate files in directories also
    containing python scripts or Jupyter notebooks

  * Fixed a warning when using Numba

  * Updates to the StarKiller Microphysics format for compile time
    variables

  * Enhancements for the `RateCollection` `Explorer` to use NetworkX 2.5

  * Updated the requirements

## 1.4.0

  * Added general support for tabulated weak rates from Suzuki, et
    al. 2016

  * Added a simple pp network example

  * Updated StarKiller Microphysics output to track latest changes in
    Microphysics network API

  * Added a core developers policy in the Readme

## 1.3.0

  * Replace double precision reals in StarKiller networks with custom
    real type `_rt`

  * Incorporate modifications to thermal neutrino Jacobian
    contributions from Microphysics (#210) in StarKiller networks

  * Simplify rate evaluation code in StarKiller networks

  * Deprecated standalone Fortran output with VODE integration.

  * `BaseFortranNetwork` is now an abstract class to require users to
    either use StarKillerNetwork or provide templates

## 1.2.0

  * Fix tabular rate bug where electron chemical potential
    contributions were not included

  * Update documentation and code comments

  * Add Numba support for Python networks

  * Enable sparse Jacobian (CSR) for StarKiller networks

  * Incorporate CUDA Fortran port for StarKiller networks including
    tabulated rates

  * Optimize rate screening evaluation for StarKiller networks

  * Fix bug to include the electron fraction and correct density
    dependence for Reaclib electron capture rates

  * Allow a nuclide to be both reactant and product

  * Updates an error message for multiple degenerate rates

  * Add example code generating a 160-isotope network

  * Fix table compilation issue for StarKiller networks

  * Moved energy generation subroutine into RHS module for StarKiller
    networks

## 1.1.1

  * pynucastro published on JOSS is archived to Zenodo

## 1.1.0

  * JOSS reviewer changes merged and pynucastro accepted to JOSS

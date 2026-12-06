# Atomic Mass Evaluation / Nubase

The Nubase / 2020 Atomic Mass Evaluations data were downloaded from:
https://www-nds.iaea.org/amdc/

The Atomic Mass Evaluation 2020 is published as Chinese Phys. C 45 (2021) 030002, 030003

The Nubase evaluation is published as Chinese Physics C 45 (2021) 030001

Note: these tables use the CODATA 2018 evaluation, so we need to use
those constants when converting between mass excess and binding energy
for consistency.

## Scripts

* `extract_spin.py` : this extracts ground-state spins from the NUBASE
  2020 and 2026 tables. It includes entries with a single spin value
  and a mass excess, including estimated masses.
  The default output is `spins2020.txt`. For the 2026 table, use `-o spins2026`.

* `extract_mass_excess.py` : this extracts the mass excess from the
  NUBASE 2020 and 2026 tables. It skips entries with missing mass excess
  and reports ground-state mass excess in MeV. The default output is
  `mass_excess2020.txt`. For the 2026 table, use `-o mass_excess2026`.

* `extract_halflife.py` : this extracts ground-state half-lives from the
  NUBASE 2020 and 2026 tables. It reports half-lives in seconds, labels
  stable nuclei `stable`, and skips entries with missing half-lives. The
  default output is `halflife2020.txt`. For the 2026 table, use `-o halflife2026`.

For each of these, you provide the name of the table as an argument, e.g.:

```
python extract_mass_excess.py nubase_4.mas20.txt
```

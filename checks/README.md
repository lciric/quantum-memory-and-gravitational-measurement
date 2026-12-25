# Reproduction notes

Use Python 3.11 or later and NumPy. Run each group in a separate writable copy of its directory. The programs use synthetic data. Some runs replace an output file. Printed digits can vary with platform and quadrature.

* In radii, run `python band.py`. Compare the numerical minima with band.csv.
* In echo, run `python echo.py > mesures.json`, `python trois.py > trois.json`, then `python marge.py > marge.json`. The last calculation uses ratios of clock rates. The intermediate table uses their logarithms.
* In six, run `python exact.py > exact.json` for the rational identities. Run `python mesure.py > resultats.json` and `python verifier.py > controle.json` for the field model and held-out comparisons. The solver is shared with the three-return paper. Six out of 108 settings did not yield an accessible intermediate station. They are retained in the output.

A successful numerical check does not establish a general theorem or verify that the apparatus can be built.

## Sequential memory

Use Python 3.11 or later. No third-party module is needed in this folder. Run verifier.py, certificat.py, equilibre.py and risque.py from memory. From memory/doublets run seuils.py and restitution.py with the parent directory intact. The outputs in JSON correspond to these six calculations. Compare parsed numbers rather than whitespace. The program verifier.py corresponds to resultats.json. These checks cover earlier phase and recovery calculations. The new two-label inequality on pages 7–9 of Doublets is analytical and is not certified by these programs.

# Quantum memory and gravitational measurement

**Lazar Ciric** · [ORCID](https://orcid.org/0009-0001-6671-0799)

Working papers and reproducibility material. These are preliminary calculations, not peer-reviewed results. The texts were developed with substantial AI assistance. Human scientific review, independent replication and literature checks remain open. The public record applies to the specific statements in the linked versions. It does not assert discovery priority.

## Start here

[Which energy level should be doubled?](01-doublets.pdf) compares three-state memories. Pages 3–9 give a recovery result and distinguish the number of classical outcomes a decoder can use. The single-bit optimum is open. Pages 1–2 concern a different decision problem. Keep the two tests separate.

[Which phase differences survive a limited quantum memory?](05-phases.pdf) supplies the delayed-information model and its bounds. [Products of response matrices](04-matrix-products.pdf) isolates a matrix comparison under explicit constraints. It assumes the response model and does not establish a physical realization.

[One bit at an unknown deadline](08-deadline.pdf) asks how large a reversible memory must be to identify a hidden bit at any of N possible deadlines with the same measurement. The exact dimension bound and the error bound for a specified cyclic realization have different scopes. Run [verify.py](checks/deadline/verify.py) with Python 3 to reproduce the finite examples.

## Reliable observations

[**Reliable phase reading after every history**](09-history.pdf) bounds the initial charge distribution of a reference that supports repeated ternary phase readings. The guarantee applies after every positive-probability history of successes and failures. The proof allows a collective readout. Run [the finite checks](checks/history/controle.py) with Python 3 and NumPy.

[**Quand aucun rayon ne convient**](10-rayon.pdf) applies that bound to a spherical shell under explicit assumptions on its equilibrium curve, radial stability, material regularity and conserved generator. The two numerical exclusions are conditional predictions for this model. Run [the rational checks](checks/rayon/rayons.py) with Python 3.

## Recovery before the next arrival

[**When must a recovery device have room for an error?**](11-sequential.pdf) gives a finite recursion for the best joint entanglement fidelity with independent orthogonal errors and energy-conserving recovery. A separate two-arrival example uses correlated errors. It distinguishes delivering each block on time from returning the pair at the end. Run [the small-instance checks](checks/sequential/sequential.py) with Python 3 and NumPy.

## Further research notes

- [What Does It Cost to Return a Quantum Clock?](02-clock.pdf) examines a three-time reading task and the cost of restoring the clock. Its results depend on the specified reading and return conditions.
- [How far apart should two averaging radii be?](03-radii.pdf) studies the conditioning of two normalized ball averages and sensitivity to the available calibration. The kernel is an input to the mathematical problem.
- [Une portée gravitationnelle lue sur trois temps de retour](06-echo.pdf) derives a conditional estimator for a static, weak-field model with a material reader.
- [Six échos pour distinguer la portée du retard du lecteur](07-six-echoes.pdf) tests the sensitivity of the preceding estimator to a shared nonlinear timing response. Chapter VI in this supplement refers to the preceding three-return note.

Some working PDFs retain draft labels from preparation. Their presence here is intentional. These calculations have been compared with earlier and contemporary work. A self-contained proof does not imply independent historical discovery. Bibliographies remain provisional. Numerical examples use synthetic data. None of the notes reports an experimental observation or a derivation of the unique law of gravity.

## Reproduction

The files in `checks` contain models and numerical checks. Follow [the reproduction notes](checks/README.md) in a fresh directory. [SHA256SUMS](SHA256SUMS) identifies the files in this snapshot. Cite the individual paper title and the exact repository revision you used. Corrections will be recorded in subsequent commits.

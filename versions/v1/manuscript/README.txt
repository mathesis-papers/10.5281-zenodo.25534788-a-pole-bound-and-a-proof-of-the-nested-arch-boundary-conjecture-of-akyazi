A pole bound and a proof of the nested-arch boundary conjecture of Akyazi-Zavadski, Berestycki and Chhita
Haobo Ma and Wenlin Zhang (2026). CC BY 4.0.

Build with Tectonic 0.17.0 using "tectonic note.tex" or run "pdflatex note.tex"
twice. The bibliography is part of note.tex.

Run "python3 check.py" with Python 3.9 or later and assertions enabled.
For each k from 1 through 12 the script evaluates the boundary entries by
(4.8) to (4.11) and the finite sum (5.4) in arXiv:2611.26570v1. The two
coefficients in each product in (5.4) carry the same global sign when
expressed via (4.12) with w = k - ell and w - 1, so it cancels.
The script checks skew symmetry, the last white row and both Pfaffians
against the reciprocal of the product on p. 13. All arithmetic is exact.
The proof for arbitrary k is in the note.

For m from 1 through 5 the script also computes the Pfaffian of the first
2m rows and columns at each N from m through m + m(m+1)/2 + 3. It uses
the first m(m+1)/2 + 1 values of L_m(N) times this Pfaffian to interpolate
in N squared. It checks agreement at the remaining three values per m.
For these five orders it checks the leading coefficient against Table 1,
tests every coefficient for a power-of-two denominator and evaluates the
polynomial at every candidate squared pole to exclude cancellation.
It also checks the four coefficients of the two-arch formula in Section 4.

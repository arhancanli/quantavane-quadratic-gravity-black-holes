Programs for "Black holes of quadratic gravity at every horizon radius but one, and the absence of particle-like vacuum solutions"
(Arhan Canli, Quantavane), version 2.2

Programs 1 to 4: Python 3.9 or newer, no other packages. Run them inside this folder. Each needs about one second or less.
Programs 5 and 6 are in the subfolder wormhole, programs 7 to 9 in the subfolder modes, program 10 in the subfolder horizon,
programs 11 to 13 in the subfolder uniqueness; they are described below.
The last line is RESULT ALL CHECKS PASSED, or the number of checks that did not pass and an exit code different from zero.
./run_and_check.sh python3 PROGRAM runs a program and fails unless this line is there and every check passed.
Equation and lemma numbers are those of the paper.

1. threshold.py         The bounds (18) for mu* = (p*)^2. Exact rational arithmetic with polynomials in 1/x. The small trial tensor gives the bounds
                        of Theorem 2 (i), which can also be checked by hand; the two long ones give 0.876154 < p* < 0.876163 (remark in Section 5).
                        This is a statement about the linear problem on Schwarzschild. It uses that there is only one mode (Lemma 9).
                        Controls: curvature with the wrong sign, another trial tensor.
2. threshold_second.py  The same, second method: the operator is built from the frame rotation and the sectional curvatures, and the integrals are
                        computed by quadrature in floating point. Also formula (17), and a random test of Lemma 9 (a). Controls as above.
3. identities.py        Exact check on random solutions (Taylor series with rational coefficients): equations (4) to (12), the Ricci tensor (5) from the
                        usual formulas, Lemma 3 (a), the equation of v in Lemma 7, and that solutions of (14) satisfy div rho = 0, L rho = mu rho.
                        Controls: Q changed by one percent of xi, a changed linear system.
4. shooting.py          Floating point. Solutions from the horizon outwards: how they leave the regions of Section 4, the values in the table of
                        Section 7, the threshold, and the value at m r_h = 1 published in arXiv:2609.21797. Control: a wrong factor in equation (3).

What a program proves and what it does not: program 1 is a proof of the sharper bounds, given Lemma 9 and (18). Programs 2 and 4 are numerical tests.
Program 3 tests identities at random points; the paper proves them by calculation. Theorems 1, 2, 13 and 24 do not depend on any program.

The subfolder wormhole (new in version 1.1): the two programs of Lemma 12, on which Theorem 11 depends. Run them inside that folder.

5. wormhole/first.py    needs python-flint (python3 -m pip install python-flint==0.9.0), about one second:   ./run_and_check.sh python3 first.py all
6. wormhole/second.py   standard library only, about 12 seconds:                                           ./run_and_check.sh python3 second.py all

Statement that both check, for the solutions with the data (20) at z = 0, in units with m = 1:
(A) for every q0 in [31/20, 313/200]: q > 0 and H < 0 for 0 <= z <= 7/4, and at z = 7/4 also B > 0, Q < 0, H' < 0;
(B) for q0 = 31/20: q > 0 and H < 0 up to z = 77/16, Q < 0 from 7/4 to 77/16, and B < 0 at 77/16;
(C) for q0 = 313/200: q > 0 and H < 0 up to z = 17/4, B > 0 from 7/4 to 17/4, and Q > 0 at 17/4.
The printed values of z in (B) and (C) are 4.8125 = 77/16 and 4.25 = 17/4.

                        first.py                                          second.py
numbers                 balls of the library Arb (python-flint)           own intervals of integers, rounded outwards
unknowns                r and H, equations of order two and four          r, s, h, G, q, p, system of first order
method                  Taylor polynomials of order 22                    Taylor polynomials of order 18
step                    1/8 in (A), 1/16 in (B) and (C)                   1/16
parts of the q0 range   16                                                64
Q and B inside a step   mean value form on 24 parts                       Taylor series of Q and B on 16 parts

On every step both find a box W with Y + [0,h] F(W) inside W; so the solution exists on the step and stays in W, and the remainder of the
Taylor formula is computed on W. Controls in both: (B) with q0 = 313/200 and (C) with q0 = 31/20 must be rejected.
"NOT certified" means that an enclosure was too wide or that the statement is false; the programs do not decide between the two.
The continuity argument that leads from (A), (B), (C) to the wormhole is in Section 8 of the paper. The programs give no enclosure of the
wormhole itself, only of its parameter q0 and of the radius of the throat.

The subfolder modes (new in version 2.0). Run the programs inside that folder.

7. modes/static_positivity.py   needs sympy, about ten seconds. The algebra in the proof of Proposition 14 with exact rational functions: the matrix P from the frame
                                components of grad rho and the sectional curvatures, the leading minors for l >= 2 and their signs on 0 < f < 1 (Sturm), the square
                                completion for l = 1, the part odd in tau. The proof in the paper can be checked by hand; the program repeats it.
                                Controls: the criterion for l >= 2 applied to l = 1, a doubled curvature term.
8. modes/cubic_first.py         needs python-flint, about one second. Lemma 23, on which Theorem 21 depends.
9. modes/cubic_second.py        standard library only, about ten seconds. The same statement.

Statement of programs 8 and 9: (1) 0.76765705009205 <= mu* <= 0.76765705009215; (2) 0.16049 < I3 < 0.16051; (3) 0.17717 < I2 < 0.17719; (4) -0.73597 < -(2/3) I2/I3 < -0.73595.

                        cubic_first.py                                    cubic_second.py
numbers                 balls of the library Arb (python-flint)           own intervals of integers, rounded outwards
unknowns                phi of second order, series of order 60           phi and f phi', system of first order, order 34
remainder               Cauchy's estimate on a disc                       Picard box on every step
start at x = 1          power series, bound on a disc                     polynomial, error bounded by its residual
Controls in both: the bracket shifted by 0.001 and the statement I3 > 0.17 must be rejected.

The subfolder horizon (new in version 2.1). Run the program inside that folder.

10. horizon/horizon_identities.py   standard library only, under one second:   ./run_and_check.sh python3 horizon_identities.py
                                The formulas in the proof of Theorem 24 on random points of solutions (one third of them with Q = 0) and random data at the horizon,
                                exact rational arithmetic: Upsilon' = -PQ/(6f), Q' = -sr(Upsilon+12B) at Q = 0, Upsilon = 6d(2 - rh^2/kappa) at the horizon, the equations for
                                B, Q, f, f-B, r^2-4f, Q/B, and the inequalities for kappa <= (3+sqrt 3)/6. The continuity arguments are in the paper and are not checked by the program.
                                Controls: a wrong factor in the first and in the second formula, and Q = 3B in place of Q = 4B, must be rejected.

The subfolder uniqueness (new in version 2.2): the programs of Lemma 35 (the certificate), on which Theorem 25 depends. Run them inside that folder.

11. uniqueness/first.cpp        C++17, no libraries:   c++ -O3 -ffp-contract=off -std=c++17 -o first first.cpp
                                ./first control        the controls
                                ./first cell 2.75 2.8  one cell 2.75 <= rho <= 2.8, rho = 1/(m r_h)^2
                                ./first all PART PARTS all 326 cells, or the part PART = 0, ..., PARTS-1 of them. All of them need about 45 minutes on one core.
12. uniqueness/second.py        needs numpy (tested with 2.1.3); other unknowns, own arithmetic, no code in common with first.cpp
                                python3 second.py control
                                python3 second.py cells FILE 11.111111111112 [part parts]     FILE contains the CELL lines of the first program
                                All cells need about 100 minutes on one core.
13. uniqueness/identities.py    standard library only: the identities used in Section 13, exact rational arithmetic on random points
    uniqueness/ci.sh            the jobs of the workflow .github/workflows/uniqueness.yml. The option -ffp-contract=off is needed, and rounding to nearest (the default).

What is proved: conditions (C1) and (C2) of Lemma 35 for every cell. The CELL lines contain the end points of the cell, the centre line (rc, e0, ..., e3 with
eta = e0 + e1 t + e2 t^2 + e3 t^3, t = rho - rc), the half width w of the strip, x1, and the constants of the strip. The second program takes end points, centre line, w and x1
as proposals, proves everything again with its own constants, and checks that the cells cover 0 <= rho <= 1/0.09 without gaps.
The theorem may be used only if the last job of the workflow ends with the line   RESULT certificate (C) PASSED
Green marks of single jobs are not enough. "OPEN" and "UNDECIDED" mean that an enclosure was too wide or that the statement is false; the programs do not decide between the two.

                        first.cpp                                         second.py
unknowns                x, s, X, X', b, g, w of equation (42)             x^2, a = s x, 1/a, X, X', b, g, y
numbers                 power series in two parameters, degree 5 and 7, with rigorous bounds for the rest (both; separate code)
order of the series     28                                                26
parts of a box          16                                                12

Names in the programs and in the paper:
  beta_1, m_1, mu_1 (b1, m1, mu1)       delta_1, theta_1, omega_1 of Lemma 34; g', beta', l' are derivatives with respect to eta
  Y, y                                  Upsilon, and y = -Upsilon/d
  lam, del, w                           lambda, 1 - lambda = d/kappa, and w of the system; in the CELL lines w is the half width epsilon of the strip
  Lemma C, certificate (C)              Lemma 34, Lemma 35
  Lemma F; Lemma Y (a), (b)             Lemma 32; the formulas for Upsilon in the proof of Theorem 24
  Lemma T+; end sets E, P, Y, F, T      Lemma 28 (a), (b); Lemmas 26, 29, 31, 32, 28
  Theorem 1 (in the comment to ETAMAX)  Theorem 24
Controls: 18 in the first and 17 in the second program; see Section 13. A wrong statement that is accepted makes the job fail.

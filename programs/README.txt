Programs for "Black holes of quadratic gravity at every horizon radius but one, and the absence of particle-like vacuum solutions"
(Arhan Canli, Quantavane), version 3.1 (the programs are those of version 3.0)

Programs 1 to 4: Python 3.9 or newer, no other packages. Run them inside this folder. Each needs about one second or less.
Programs 5 and 6 are in the subfolder wormhole, programs 7 to 9 in the subfolder modes, program 10 in the subfolder horizon,
programs 11 to 13 in the subfolder uniqueness, the programs of Theorem 36 in the subfolder middle and those of Theorems 39 and 56 in the subfolder small; they are described below.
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

The subfolder second_branch (added in version 3.0): solutions_two.py, floating point, needs numpy, a few seconds. No theorem depends on it.
It repeats the "solutions II" of arXiv:2212.13357 and shows the jump of the second derivative of f at the light ring (Section 1.3).
Control: the same calculation for the known black hole.   ../run_and_check.sh python3 solutions_two.py

The subfolder wormhole (added in version 1.1): the two programs of Lemma 12, on which Theorem 11 depends. Run them inside that folder.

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

The subfolder uniqueness (added in version 2.2): the programs of Lemma 35 (the certificate), on which Theorem 25 depends. Run them inside that folder.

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
The k and j in the CELL lines are lower bounds for the constants k, j of Lemma 34 (the maxima over the strip), not the pair that is used. The program looks for a pair that is not
smaller and satisfies the inequalities (K2) of that lemma. With the printed numbers themselves these inequalities can fail.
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

The subfolder middle (added in version 3.0): the programs of Lemma 37, on which Theorem 36 depends for 0.2 <= m r_h < 0.3. Run them inside that folder. The workflow is .github/workflows/middle.yml; ci.sh contains its jobs.

first.cpp, second.py    the two programs of the subfolder uniqueness for the 1389 intervals [i/100, (i+1)/100] of rho, 1111 <= i < 2500 (called base cells). The conditions that are tested are the same.
                        Changed is the arithmetic, because the strips are narrower: the coefficients of degree at most 2 are sums of two doubles, the steps are shorter for narrow boxes, the unit
                        of zhat is changed by powers of two, and the second program takes 1/a from the enclosure of a after every step. See Section 14.2 of the paper.
                        c++ -O3 -ffp-contract=off -std=c++17 -o first first.cpp   (on x86-64 with -march=x86-64-v3: a fast fused multiply-add; the result is the same without it)
                        ./first control ; ./first cell 24.09 24.10 ; ./first all PART PARTS ; python3 second.py control ; python3 second.py cells FILE 24.09:24.10
                        One base cell needs up to some minutes with each of the two programs. BATCH=40 in the environment makes the second program use less memory.
identities.py           the identities, exact. arithmetic.cpp, arithmetic.py: operations of both programs on random elements against exact rational numbers.
reference.py            a solution with 60 digits in decimal arithmetic, without intervals. containment.py first|second compares the enclosures of a program after every step with it, for the boxes of the
                        controls and the strips and boxes of strips.txt (CELL lines of six base cells). This is a test at some points of the boxes, not a proof. It needs the compiled program first in this folder.
complete.py             compares the lists of both programs for one run of all base cells, without any tolerance.
complete_all.py         the same for the two runs of December 2026, see below. some DIR LIST: the base cells of a list are certified by both programs.
same.py                 the programs of these two runs differ in one number (SHA-256).
ci.sh, cells_few.txt    at every change the workflow runs test (all controls), the six base cells of cells_few.txt with both programs, and few (reads their results); less than 60 minutes together.
                        Started by hand with the option "all" it also runs containment and all base cells: 20 jobs for the first and 40 for the second program, some hours. The theorem may be used only if then
                        the last job ends with the line   RESULT middle PASSED   and the line COMPLETE before it says   left open: 0

The two runs of December 2026. In the first one (named 86b in the comments; 1389 base cells, both programs) first.cpp gave up a box after 12 halvings, and eight base cells between rho = 23.98 and 24.21 stayed open:
the box that contains the Schwarzschild solution, eta = 1/rho, has to be smaller there. The second run (named 87) repeated the 40 base cells of cells.txt, 23.9 <= rho <= 24.3, with the limit 20 (DEPTH in first.cpp)
and no other change. DEPTH only says when the search gives up; a box that is undecided then is reported as open. The first.cpp in this folder has the limit 20, so a new run of all base cells needs no supplement.
To join the two runs: the files cells_* and second_* of the first one in the folder all86, first_* and second_* of the second one in all87, then ./ci.sh join. The second program of the first run
reports "open: covering" in each of its 120 files because of the eight base cells; complete_all.py accepts this only if everything that is open lies in a base cell of cells.txt.

The subfolder small (added in version 3.0): the programs of Section 15 (Theorems 39 and 56). The workflow is .github/workflows/small.yml; ci.sh contains its jobs. Run them inside that folder.
Every program prints one line RESULT and ends with exit code 1 if anything is open. The result that counts is the last job: RESULT small radii PASSED, after a line COMPLETE ... left open: 0.
entry.py, order_wide.py, throat.py, tube_order.py and mkpoly.py need numpy (tested with 2.1.3), the others only the standard library; programs in C++ need C++17, the option -ffp-contract=off and
rounding to nearest. mkpoly.py has to be run once before rise.cpp, outer2.cpp and zone3.cpp are compiled; it writes poly.h from fit.json.

input  program          job (ci.sh)              used in                 what is proved if it prints PASSED
(I1)   early.py         limit exit               Lemma 46 (b)            a bound is negative on 100 intervals of kappa
(I2)   entry.py         small entry              Lemma 52 (K0) to (K6)   rates of the deviations from two surfaces
(I3)   order_wide.py    small order              Lemma 52 (F)            inequalities F3 to F7 on boxes, 0.05 <= R <= 0.16
(I4)   rise.cpp         small rise, rise0-rise3  Lemma 52 (R1) to (R3)   every solution from the boxes reaches one of three end conditions
(I5)   zone3.cpp        limit zone               Lemma 51                the same from R = 0.16 outside of an interval of q; inside of it the inequalities F3 to F6 or an end condition; 116 cells
(I6)   throat.py        limit tube               Lemma 58 (a), (b)       a tube and a cone are preserved
(I7)   outer2.cpp       limit up                 Lemma 58 (c)            the end conditions from q = 1
(I8)   tube_order.py    limit torder             Lemma 58 (d)            F3 to F7 in the tube, 0 <= R <= 0.16
       check_id.py, identities2.py, constants.py                         identities (exact) and constants (floating point) of Section 15
       point.py         limit zone                                       one solution of zone3 against a separate integration in floating point
       complete_zone.py, complete_small.py       last job                nothing missing, common end points equal

The system: r' = w r, w' = q/6 - v w - w^2, v' = 1 - v^2 - q/2, q' = P, P' = v P + R Q, R = r^2, 2 v P = 2 q - q^2/2 - 6 R B, B = 1 - 2 v w - 3 w^2, Q = q - 12 w^2 - 12 v w (Section 15.4).
The end conditions, at a point with w > 0: 1. Q > 0;  2. B < 0;  3. B > 0 > Q, P/w + q < 0, q >= 0.
Names: programs phat or p = the paper's w p^ ; pi = p^ ; sigma, nu, c, c3 as in Lemma 49; h = Gamma; Pt = P^ ; ups, w (check_id.py) = psi, chi; a, b or al, be = deviations a, b; S = q + 3R; th = q/S;
e (rise.cpp, early.py) = r_h^2; e (order_wide.py, tube_order.py) = (q - 3R)/R^2; F3 to F7 as in the paper; in zone3: kinds low, mid, high = q below, in and above [0.6430, 0.6466]; E1, E2, E3 = the end conditions 1 to 3; T = the tests F3 to F6 on every step.

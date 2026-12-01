# Numerical Methods for Singular Root-Finding in MATLAB

An undergraduate numerical analysis project examining why classical Newton iteration can fail at a singular root, and how damping and variable transformations affect convergence. The project compares seven algorithm configurations on a benchmark with a known solution.

## Problem and theoretical motivation

The benchmark is the real cube-root function

$$
f(x)=\sqrt[3]{1-\frac{2}{3x}},\qquad x>0,\qquad p=\frac{2}{3}.
$$

Near the root, the function behaves like a constant times the real cube root of the signed error. Its derivative is singular at the root, so the usual assumptions for quadratic Newton convergence do not apply.

For damped Newton, the update is

$$
x_{n+1}=x_n-\lambda\frac{f(x_n)}{f'(x_n)}.
$$

Writing the signed error as $e_n=x_n-p$, the leading local error relation is $e_{n+1}\approx(1-3\lambda)e_n$. Thus standard Newton ($\lambda=1$) is locally repelling, $0<\lambda<2/3$ gives local contraction, and $\lambda=1/3$ cancels the leading linear term. For this benchmark, the exact error recurrence is $e_{n+1}=(1-3\lambda)e_n-(9/2)\lambda e_n^2$ in exact arithmetic away from the singular point, so the latter choice has local quadratic convergence.

## Methods

- Standard Newton iteration.
- Fixed damping with factors 1/3, 1/2, and 2/3.
- Adaptive damping using a local exponent estimate and the known benchmark root, clipped to [0.1, 0.5].
- Secant iteration, which uses function values rather than derivatives.
- Variable transformation using $u=f(x)$ and $x=2/[3(1-u^3)]$. The implemented iteration applies Newton to the inverse-map equation with a triple zero in $u$, not to a regular simple zero. Its update is $u_{n+1}=u_n(2+u_n^3)/3$, giving an asymptotic absolute error ratio of $8/27$ in the original variable.

## Experiment and selected results

Initial value: 0.68; second secant value: 0.69; tolerance: 1e-12; maximum iterations: 30. The following final root errors are from the original MATLAB report. An independent double-precision Python implementation reproduced the reported rounded values and iteration counts.

| Method | Final absolute root error | Iterations |
| --- | ---: | ---: |
| Standard Newton | 3.09e-2 | 30 |
| Damped Newton (lambda = 1/3) | **1.11e-16** | **4** |
| Damped Newton (lambda = 1/2) | 1.29e-11 | 30 |
| Damped Newton (lambda = 2/3) | 1.27e-2 | 30 |
| Adaptive damped Newton | 8.33e-15 | 8 |
| Secant | 6.07e-3 | 30 |
| Variable transformation | 3.71e-13 | 20 |

![Verified true root-error curves](figures/verified_root_errors.png)

*Independent Python verification of the original update and stopping rules; all curves use the same true root-error metric. This figure is not an original MATLAB output. Zero errors, if present, are displayed at a positive plotting floor.*

Fixed damping at 1/3 is particularly effective for this benchmark. Damping at 1/2 gives a local linear contraction factor of 1/2 in magnitude. The boundary case 2/3 is not a strict first-order contraction and shows little improvement over 30 iterations. Standard Newton and the secant configuration do not reach the requested tolerance in this experiment; this does not establish general divergence of the secant method.

## Original figures and diagnostic correction

The original coursework figures are retained for transparency: [convergence curves](figures/original_error_curves.png) and [error ratios](figures/original_error_ratios.png). In the original implementation, the first six histories recorded successive-iterate differences, while the transformation history recorded true root errors. The original plots therefore mix two metrics despite their labels. This portfolio version corrects the MATLAB diagnostic histories to use the true root error for every method, while retaining the update formulas and original stopping criteria. The summary table reports final root errors, as in the original report.

## Running the MATLAB experiment

Download or clone the repository, set the MATLAB Current Folder to the project root, and run:

```matlab
main
```

The script contains the experiment driver and local solver functions, prints numerical summaries and a ratio table, and opens two diagnostic figures. It uses standard MATLAB functions, including `movevars` (a modern MATLAB release is required), and needs no external datasets or additional toolboxes. The adapted MATLAB script has been reviewed but has not been executed in MATLAB in this preparation environment. The Python check above independently mirrors the numerical iteration; it is not a MATLAB execution test.

## Limitations

- The adaptive exponent estimator explicitly uses the true root, which is available only because this is a controlled benchmark. It is not an out-of-the-box adaptive method for an unknown root.
- The first six methods stop based on successive-iterate differences, while the transformation method stops on the true root error. These are the original stopping criteria, so iteration counts are not a fully standardized comparison.
- Only one benchmark and one initial-value setting are studied. Local convergence results do not guarantee global convergence, and the original algorithms have limited safeguards for domain violations or singular derivative evaluations.
- Error ratios near floating-point precision can be noisy; zero or invalid denominators are excluded from ratio diagnostics. Exact floating-point results may vary across platforms.

## Repository structure

```text
main.m                             # Experiment and solver functions
README.md                          # Project overview and results
figures/verified_root_errors.png   # Independent verification plot
figures/original_error_curves.png  # Original report figure (mixed metrics)
figures/original_error_ratios.png  # Original report figure (mixed metrics)
.gitignore                         # Local/generated files
```

## Project context and attribution

Originally completed as undergraduate numerical analysis coursework. As disclosed in the original report, ChatGPT, Gemini, and DeepSeek assisted with MATLAB development, numerical method implementation, and LaTeX formatting; the author reviewed and revised the assisted work and took responsibility for the submitted experiments and interpretation. This portfolio adaptation also uses AI assistance for documentation and diagnostic corrections. The original assignment brief was unavailable during this preparation; the source report and its matching code were used instead. No new MATLAB experimental results are claimed.

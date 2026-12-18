# The harmonic fibres

Certificate for the theorem on the harmonic fibres: the ordered four-branch curve has no rational point over a = 2, −1 or 1/2. The 15 real pairs at a = 2 and the 26 real classes at a = −1 are checked; the rational change F ↦ (F+1)/2 handles a = 1/2.

Proof.pdf gives the argument and Proof.tex its source. The proof is computer-assisted. It uses no height cutoff and no inference from failed rational reconstruction.

## Replay

Use a clean Python environment with the versions in requirements.txt and run the following in the extracted directory.

    python3 -m pip install -r requirements.txt
    bash replay.sh

The replay writes its outputs to a temporary copy. It recalculates both real lists, performs the contraction, reduced coefficient, monodromy and unit checks and compares the complete certificates. Different FLINT versions may choose different valid lattice bases or print different interval endpoints. The comparison enforces the recorded versions' output. The independent integer check needs only Python and does not verify the analytic inputs. Run it with python3 integer_check.py. The program independent_logs.py recomputes the 41 values of log|J| from the enclosed roots with mpmath, which shares no code with FLINT, and checks equality of all 287 integer floors. The two sieve programs independently require each entire scaled ball to lie strictly between the recorded integer and its successor. This implies the weaker error bound used in the proof.

The Lean file was checked separately with lean4-wasm 0.0.0, -j2 -DElab.async=false. See lean.log. It covers the projective weights, rounding and length contradiction, and transfer within a pair. It is not a formalization of the analytic argument, geometric theorems, or the executable verifier. The replay runs Lean if installed.

## Certificate guide

- two and minus use local indices in two different real chambers. In two/full.log the first two entries are the pair. In minus/full.log the second entry records the target change to one half. Final columns give a short enclosure of the invariant and a lower exponent for squared orthogonal lengths.
- The 41 deep/*.json files are proposed root centres with ordered cycles. In each, x[0:48] lists source coordinates, with a dummy zero in the infinity slot and x[48] the scalar. s records the marked zero and pole as indices. cs gives the target slot and cycle for each point. Only the interval and continuation tests establish the input solution and its class.
- certs/*.json includes the projective invariant, scaled log integers, unimodular basis change and reduced coefficient enclosures in ascending power order. U is the first double factor, V its companion. These are ball enclosures in an auxiliary frame. They are not claimed to be rational numbers.
- certify.py is the verifier entry point. census.py contains the seed. refine.py defines the equations. pade.py checks the 15-parameter reconstruction. track.py uses inverse roots and univalent growth bounds. sieve.py handles the discriminant ratio and the log lattice.
- uniform.py, refine.py and high.py include the optional numerical discovery route. For a fresh numerical search use a disposable copy of each folder, run refine.py and then high.py. The proof replay uses the supplied deep data, so it does not depend on convergence of the search or sparse solver. Use certify.py for validation, not the exploratory standalone functions in exact.py or track.py.

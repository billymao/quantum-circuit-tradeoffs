# Exponential Separations in the Cost of Parameterized Quantum Circuits

Companion software by V. Armaos · v1.1.0 · [Software citation](CITATION.cff) · [BibTeX](citation.bib) · [Verification log](checks.txt)

Compare fixed circuits for an entire one-parameter evolution. Compute a lower bound from eigenvalues, generate gate sequences, and check the examples in the manuscript. Python 3.10 or later is sufficient. There are no third-party dependencies.

## Start with the 20-qubit example

Run these commands from the repository root.

~~~sh
python3 code/spectrum.py --budget 16 1 -1 0:1048574
python3 code/spectrum.py --budget 17 1 -1 0:1048574
~~~

Each argument gives an eigenvalue, optionally followed by its multiplicity. These spectra have two nonzero eigenvalues, +1 and −1, and 1,048,574 zeros. For exact synthesis with linear control, 16 non-Clifford gates at zero require at least 640 CNOTs. At 17 the lower bound is 453. A 500-CNOT budget rules out the first case. Feasibility in the second case remains open. A circuit using 112 non-Clifford gates fits in 452 CNOTs.

The spectral calculator works with rational numbers and assumes no ancillas. For negative fractions, put `--` before the list of eigenvalues. The default control exponent is one. Use --alpha 1/2 for square-root control. A zero lower bound gives no exclusion. It does not certify that a circuit exists.

## Construct a circuit

From the repository root, run the following Python block. Angles are in radians and wire zero denotes the leftmost bit of the mathematical ket. Gate tuples are in chronological order. Each tuple contains either 'cx' with a control and target or 'u' with a wire and a two-by-two matrix.

~~~python
import sys
sys.path.insert(0, "code")
from tradeoff import Circuit

programs = [Circuit(20), Circuit(20, alpha=0.5, L=256),
            Circuit(20, width=20), Circuit(20, budget=112)]
print([(c.cnot_count, c.t0) for c in programs])
# [(524288, 0), (3072, 0), (380, 496), (452, 112)]

plan = programs[-1]
gates = plan.gates(0.37)                  # Conditional phase, 452 CNOTs
excitation = plan.excitation_gates(0.37)  # Order-ten excitation, 490 CNOTs
~~~

The CNOT sequence is fixed for all real angles. Every installed stage contributes to its cost. A non-Clifford gate that cancels at zero can still contribute to t0. The width and gate-count settings are alternative constraints. Constructors give upper bounds. The largest admissible number of eliminated controls can cost more than a smaller choice.

For finite error, max_order sets the last allowable order. By default the program certifies mask bias over all control words, which may take exponential classical time and memory. Disabling certification leaves a randomized construction with no deterministic error guarantee.

The tolerance bounds the mathematical approximation error. Floating-point evaluation adds rounding error. Near either sign of π the angle recursion uses a complementary angle to preserve differences too small to resolve in the sine. Run **python3 code/check_endpoints.py** to compare full unitaries near both endpoints and cross-check all three cost formulas against the emitted circuits for 2–10 qubits.

For the conditional phase of Eq. (1), the first program attains the exact 524,288-CNOT minimum when every local gate is Clifford at zero and moves by little-o of the square root of the absolute angle. Figure 4 uses that result at budgets zero and one, since a circuit closing to identity cannot contain exactly one non-Clifford gate at zero. The spectrum calculator uses only eigenvalues, giving the general lower bound of 524,268 at zero budget.

## Compute asymptotic rates

~~~sh
python3 code/resources.py --alpha 1/2 --sigma 1/4
python3 code/resources.py --alpha 1 --beta 2/5 --lam 9/50
python3 code/resources.py --alpha 1 --beta 2/5 --lam 9/50 --tau 7/10
python3 code/resources.py --alpha 1 --tau 1
~~~

The first two commands return optimal rates of 0.375 and 0.13 under a width constraint, both at order two. The last two return intervals for the actual gate budget. Only the third command gives a collapsed interval. Omitting beta selects exact synthesis. The reported rate is the asymptotic base-two logarithm of the CNOT count per qubit. A zero rate alone does not imply linear cost.

| Option | Resource |
| --- | --- |
| --alpha | Control regularity exponent |
| --sigma | Fraction of encoded qubits supporting Pauli mixing |
| --tau | Non-Clifford gate budget at zero divided by the number of qubits |
| --beta | Base-two logarithm of inverse error per qubit |
| --lam | Base-two logarithm of allowed aggregate sensitivity per qubit |

## Reproduce the results

~~~sh
python3 -B reproduce.py
~~~

Run with Python assertions enabled. To check the original files on Linux, run `sha256sum -c SHA256SUMS` before regeneration. The manifest includes numerical output that can differ in the last digits across platforms. The script regenerates the data, plot coordinates, example circuits and [check log](checks.txt). The full check builds a 524,288-CNOT circuit explicitly and needs more memory than the calculators. For a smaller test run any command listed in the log.

| Result | Generator or check | Data |
| --- | --- | --- |
| Fig. 1, three exact costs and width law | [resources.py](code/resources.py), [tradeoff.py](code/tradeoff.py) | [counts](figures/counts.csv), [rates](figures/phase.csv) |
| Fig. 2, commutator tree | [hierarchy.py](code/hierarchy.py) | [TikZ](figures/commutator.tex) |
| Fig. 3, sensitivity and accuracy | [resources.py](code/resources.py), [sampled.py](code/sampled.py) | [cut through the diagram](figures/sensitivity.csv) |
| Fig. 4, actual gate budgets | [budget_plot.py](code/budget_plot.py), [check_packed.py](code/check_packed.py) | [finite](figures/finite_budgets.csv), [asymptotic](figures/budgets.csv) |
| Original-basis corollary and endpoint accuracy | [check_geometry.py](code/check_geometry.py), [check_endpoints.py](code/check_endpoints.py) | 27 local axis and marking cases, 130 full-unitary comparisons |
| Spectral and component bounds | [spectrum.py](code/spectrum.py), [check_geometry.py](code/check_geometry.py) | 812 exact matrices and 22,082 component orderings through length ten |
| Appendix J, variational energy updates | [variational_update.py](code/variational_update.py) | 210 circuit checks through eight qubits |
| Selective phase | [selective.py](code/selective.py) | All input columns through seven qubits at selected angles |

Each plot has editable TikZ source in figures. The color and library declarations for compiling them are in [figures/preview.tex](figures/preview.tex). From the repository root run **tectonic figures/preview.tex** to build the four figures if desired. The TeX build is independent of the Python checks.

## Excitations and verification

~~~sh
python3 code/excitation.py 2
python3 code/verify.py 1 2 3 4 5
~~~

The first command emits OpenQASM 3 with symbolic theta. See the [double](examples/double.qasm) and [triple](examples/triple.qasm) examples. The second command checks every matrix column of the generated gate lists at all angles for these orders using exact Laurent-polynomial arithmetic. It operates directly on the gate objects before OpenQASM serialization. The finite optimality result assumes local gates are Clifford at zero and local displacements vanish faster than the square root of the absolute parameter.

The other circuit simulations use floating-point matrices at specified angles. The selective phase test accounts for the omitted global phase. Deliberately biased short lists in sampled.py are checked against their own analytical bounds. A separate list generated at tolerance 0.1 is checked against its required bias. Last-place numerical differences can occur across platforms. The tests supplement the proofs.

## Control exponents at thresholds

The calculators and generators share [control.py](code/control.py). Python floats are read through their shortest round-trip decimal, without rounding to a nearby rational. Both 0.2 and Fraction(1, 5) select order five. For an exact nonterminating decimal, pass Fraction(1, q) directly instead of computing a floating-point reciprocal. The command-line calculators also accept fractions such as 1/5.

Run **python3 code/check_thresholds.py** to test boundaries through order 32. For the 40-qubit conditional phase, 0.2 gives a spectral lower bound of 77 CNOTs. The next representable float above 0.2 gives order four and a bound of 298.

## Variational energy updates

Run `python3 -B code/variational_update.py` for the Appendix J circuit checks. The module also exposes a gate-list generator for the intermediate regimes of the variational trade-off. The full reproduction command runs these checks as well.

## Version and citation

Version 1.1.0 adds the Appendix J energy circuits and updates the finite gate-budget plot. It fixes numerical accuracy near ±π, the treatment of control exponents at reciprocal integers, small-register cost formulas, and extreme values of the tolerance and gate budget. These changes supersede the corresponding v1.0.0 examples.

Use [CITATION.cff](CITATION.cff) or [citation.bib](citation.bib) and include the revision identifier when citing a particular checkout.

OpenAI's ChatGPT and Codex assisted with the mathematical analysis, implementation, checks and documentation.

## License

The companion software is available under the [MIT License](LICENSE). Keep the copyright and license notices in copies or substantial portions of the software.

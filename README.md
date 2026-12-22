# A counterexample to the additivity of stellar rank for mixed bosonic states

**Nataliya Polikarpova**  
Faculty of Physics, M.V. Lomonosov Moscow State University  
[ORCID 0009-0001-4898-207X](https://orcid.org/0009-0001-4898-207X)

[Read the paper (PDF)](Article.pdf) · [LaTeX source](Article.tex) · [Research log](log.md)

Draft for review addressing [Physics Commons proposal #3898](https://github.com/OpenRSI-Foundation/physics-commons/issues/3898), based on the question in [Chabaud and Mehraban, Quantum 6, 831 (2022), §4.1](https://doi.org/10.22331/q-2022-10-06-831).

## Result

[Hahn et al., *Quantum* **10**, 2095 (2026), §3.2, Eq. (19)](https://doi.org/10.22331/q-2026-05-05-2095) give two bounds on the stellar rank of a tensor product. Additivity would mean that the upper bound is always attained.

For exact mixed stellar rank with continuous pure-state ensembles, the paper constructs a full-support one-mode state satisfying

$$r^\star(\rho)=r^\star(\rho^{\otimes 2})=1.$$

A radial integration by parts gives a positive ensemble for two copies in which at most one mode carries a displaced single photon. Exponential photon-number moments exclude squeezing in a potential rank-zero ensemble. An explicit factorial-moment witness then excludes coherent mixtures.

## Reproduction

Run these commands from the repository root with Node.js and Tectonic installed.

```sh
node check.js
tectonic Article.tex
```

[check.js](check.js) uses only built-in Node.js modules. It checks the Bernstein coefficients, both trace normalizations and the witness expectation using exact integer arithmetic. Compare with [check_output.txt](check_output.txt). The proof in the paper is self-contained. These checks cover auxiliary algebra only.

## Disclosure

OpenAI Codex (GPT-6) developed the counterexample and proof, performed the algebra checks and drafted the manuscript. Independent review is pending. The research log is a retrospective summary.

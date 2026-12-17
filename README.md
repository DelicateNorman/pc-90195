# PC-90195 · Constant-rate XYZ product codes beyond cube-root distance

[Proof (PDF)](proof.pdf) · [Source and references](submission/proof.md) · [Outputs](check_output.txt) · [Work log](log.md) · [Timestamped technical excerpts](trace/actions.jsonl)

For every fixed $\epsilon>0$ we obtain binary XYZ products of bounded check and qubit degrees, rate at least $1/122$, and distance $\Omega_\epsilon(N^{4/9-\epsilon})$. All three input matrices have both dimensions of order $N^{1/3}$. This answers the intermediate question about beating the cube root in [PC-90195](https://github.com/OpenRSI-Foundation/physics-commons/issues/2001); it is a **partial result** on the main question about exponent $2/3$.

The construction uses five biregular socket graphs grouped into three Tanner graphs. Detection in three pairwise quotients deals with singular matrices. Local polynomial left inverses let us prove that each detected center must be near a large set of errors. A hierarchy of graph sizes and degrees supplies the three estimates for the same code. This is an asymptotic existence proof, not a practical parameter recommendation or an efficient decoder.

## Reproduction

Python 3.12 with the standard library, assertions enabled. From this directory:

~~~sh
python3 -IBS submission/detect.py
python3 -IBS submission/peel.py
python3 -IBS submission/ball.py
~~~

These diagnostics check the detection lemma by exhaustive small-case binary linear algebra, the two-stage inverse by symbolic recovery and the local vanishing statement by a separate rank test with free boundary values. The first test uses every choice of binary matrices with one or two rows and one or two columns up to simultaneous relabeling of the three axes. The tests are finite; the proof is mathematical. There is no official automatic verdict. The pinned proposal calibration is separate; see log.md.

We use the product of [Leverrier, Apers and Vuillot](https://arxiv.org/abs/2011.09746v3), with signs as in the proposal. See the proof for related work and the precise statement.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), solvers, 50% each, supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) performed research, derivations, programming, verification and drafting. Original text and data CC BY 4.0. Original software Apache-2.0. Cited material retains its own terms.

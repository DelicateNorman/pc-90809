# Research and verification log

All work described here took place on 2026-12-26 UTC. The selected timeline is in [trajectory.md](trajectory.md).

## Prior work and scope

The [problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/6353) and current listing were checked against the [official data](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json). The question asks for the fixed-input estimate for arbitrary positive trace-preserving maps. The listed first target is $m=3,k=2,n\ge3$. The second is $m=4,k=3$ for decomposable maps. This contribution addresses the first and gives a general next-to-last sum estimate. It leaves the second unchanged.

- [Abylkairov, #6426](https://github.com/OpenRSI-Foundation/physics-commons/issues/6426), [pinned proof](https://github.com/sultan11th/physics-commons-research/blob/866c7b014bd0b919222010fd57482be4a1fe3eff/pc-90809/proof.md). Theorem B applies to $m\ge3$ and $K-1\le mn$ for all positive trace-preserving maps. The exact Theorems A and E have additional hypotheses. The pair bound and the reduction to a single small Schmidt coefficient are used here.
- [#6854](https://github.com/OpenRSI-Foundation/physics-commons/issues/6854), [pinned proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc90809/blob/b7698dd8163476acf7b1d18281e7d840f9972301/phase.md). The phase estimate supplies our one-vector inequality. Applying it only on $k-N$ vectors reduces the loss. The earlier exact cases such as qubit outputs remain available separately.
- [vom Ende and Cichy, Corollary 1](https://arxiv.org/abs/2505.15615v2) gives the block-positive lower bound. We rederive the strengthened phase version.
- [Song and Chen, Theorem 10(ix)](https://arxiv.org/abs/2508.11308v2) treats absolute extrema for decomposable witnesses. [Jiang, Qiu and Yu, Theorem 1](https://arxiv.org/abs/2609.06617v1) gives the absolute maximum of Ky Fan negativity of partial transposes. Those results optimize over input data. Our estimates depend explicitly on the given Schmidt coefficients. No claim is made of an exhaustive search of unpublished work.

## Independent checks

The reduction keeps the map in a fixed Schmidt basis. Only the pair $(m-1,m)$ is omitted, so lowering earlier coefficients increases the excess for every fixed projector. No normalization is done during this reduction. For fewer pairs one cannot assume this argument without a separate proof. The restricted extension after the reduction concerns only the specified one-small-coefficient family.

The ordered-weight argument in (4) uses the two facts that normalized nonzero upper components are orthogonal and that their positive negative-Rayleigh contributions sum to at most $N$. As a separate proof of the same uniform bound, (8) averages (5) and (6) with a coefficient depending only on a normalized upper component. In particular (8) does not require the sorting inequality. Formula (9) is obtained using $1-\mu=3(1-b)/(3+b)$.

We checked the endpoint cases $b=0,1$, vanishing $s_{m-1}$, tied Schmidt coefficients, $r=0,1$, dimension restrictions and the equality examples for transposition. For $b=1$ the bound also follows directly from $C\ge-I$ in the reduced case. At $b=0$ the last row drops out. The matrix tests include $m=3,n=2$, cases $m>n$ and $m=9,n=4$ where $k=35$ is close to $mn=36$.

The rational check uses Bernstein coefficients on 128 subintervals, independent of the proof's quadratic lower bound on the quartic. Two smaller candidate upper bounds fail this certificate. Other controls check an invalid parameter extension and malformed weight inputs. The sorted-weight check enumerates binary vectors of sum at most $N$ and all nonincreasing step vectors. These are the vertices because two fractional coordinates of the first polytope can be perturbed in opposite directions, a single fractional coordinate cannot saturate its integer sum limit, and the second polytope has the step-vector expansion by successive differences.

The spectral test evaluates the eigenvalue sums of the original and reduced matrices, the spectral positive part in (8), the refinement (9), and (4) and (7) on both maximizing and independently sampled projections. It uses double precision and an absolute tolerance of $2\times 10^{-8}$. The transposition examples may have equality up to rounding. The two invalid matrix controls respectively violate trace preservation and positivity. The scripts are local tests and have no status as an official Commons checker.

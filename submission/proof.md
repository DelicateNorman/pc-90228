# Strong locking, channel formation cost and predictable copies

**Physics Commons PC-90228 / Partial result / 17 December 2026**

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

## Results

We address the strong data-locking question of Guha et al. [1] in the conventions of [2]. We prove two converses.

1. Even weak locking capacity is bounded by the **parallel entanglement cost of the channel**. For Winter's symmetric channels $S_k:\mathrm{Sym}^k(\mathbb C^d)\to\mathbb C^d$ [3], which retain one tensor factor, we compute this cost exactly, obtaining
$$
 L_{\rm S}(S_k)\le L_{\rm W}(S_k)\le
 \log_2(d+k-1)-\frac{k}{d+k-1}\log_2 k .                             \tag{1}
$$
This holds for arbitrary encodings across channel uses. It is strictly below classical capacity $\log_2 d$ for $d,k>1$. Classical capacity here follows from output dimension and sending orthogonal repeated letters. Quantum capacity is zero for $k\ge2$ by antidegradability: the environment has another copy of the output marginal.

2. We rule out positive strong rate in a broad class of proposed constructions on these channels. In particular, the straightforward extension of Winter's repeated basis letters with a sublinear key to two or more copies available to the observer gives **zero** rate. The proof covers arbitrary stochastic maps to strings, coherent superpositions in the repeated-letter spaces, and approximate local predictions, without any independence between uses. It allows arbitrary key-dependent collective decoding. The restriction is on how the received systems are correlated with other systems in the intercepted state.

We do not decide whether $L_{\rm S}>Q$ is possible for some channel, or even whether $L_{\rm S}(S_2)>0$ without the restriction in part 2.

## Conventions and relation to earlier work

Use base-two logarithms except for $\ln$, and write $h_2$ for binary entropy. There are $m$ equiprobable messages $M$, an independent uniform key $K$ of size $s$, and average decoding error $e$. The observer may perform an arbitrary POVM, with result $Y$, on the encoded input (strong) or the channel environment (weak). We only need
$$
 I_{\rm acc}=\sup I(M;Y)=o(n)
$$
at block length $n$. In particular if posterior total variation from uniform is at most $\varepsilon\le1/2$ either per outcome or on average for each measurement, then
$$
 I_{\rm acc}\le h_2(\varepsilon)+\varepsilon\log m .
$$
Indeed couple each posterior optimally to uniform, bound the entropy difference by the error indicator and the entropy on mismatch, then use concavity. One can absorb the last term into the rate bounds below. We assume $\log s=o(n)$ and $e\to0$; no waiting for a memory to decohere.

We start from the information comparison of [1, Theorems 10–11]. Unlike [1, Definition 17 and Theorem 18], the second result does not assume that Bob's decoder has a key-independent quantum measurement stage. The observer uses extra systems unavailable to Bob. Winter [3, Remark 1] distinguishes averaged and outcome-wise criteria. His positive **weak** construction on $S_2$ gives the observer just one copy. His last discussion suggests using $k$ repeated letters and studying $k-1$ copies at the observer. Our negative result applies when there are at least two accessible copies, under the local condition below. The extensive key in [4, (61)] and finite-memory assumptions in its recycling discussion are outside the present model.

## The channel-cost converse

Let $B,E$ denote entire output and environment blocks for a channel isometry applied after encoding. Write $\sigma$ for the input state averaged over message and key; purify it with $R$, obtaining the pure state on $RBE$ after the isometry. All the entropies not involving $M,K$ can be evaluated on this averaged state. For any rank-one POVM on $E$ with classical record $J$, Fano and data processing give
$$
 \begin{aligned}
 (1-e)\log m-h_2(e)
 &\le I(M;BK)\\
 &\le I(M;B)+\log s\\
 &\le I(M;J)+I(M;B\mid J)+\log s\\
 &\le I_{\rm acc}+H(B\mid J)+\log s.
 \end{aligned}                                                       \tag{2}
$$
The observer can implement this POVM even from the input by applying the channel isometry. The $BM$ marginal is unchanged on forgetting $J$, and $H(B\mid MJ)\ge0$ since both conditioning variables are classical.

The minimum of $H(B\mid J)$ is the entanglement of formation $E_F(R:B)$, the convex roof of the pure-state marginal entropy. Indeed rank-one effects give pure ensembles. Conversely, in a Schmidt basis of the purification with positive coefficients $\sqrt{\lambda_i}$, write desired subnormalized ensemble vectors on $RB$ as $\sum_i c_{ji}|i\rangle$. Then $\sum_j c_{ji}\bar c_{jl}=\lambda_i\delta_{il}$. Vectors with coordinates $\bar c_{ji}/\sqrt{\lambda_i}$ give the required effects on the purifying support. Complete on its orthogonal complement. A finite optimal ensemble exists by compactness and finite-dimensional convex hull reduction.

Maximizing over the average input bounds this term by $E_F(\mathcal N^{\otimes n})$, where the formation cost of a channel is the maximum output-reference entanglement of formation over purifications of its inputs. Thus
$$
 L_{\rm S}(\mathcal N)\le L_{\rm W}(\mathcal N)
 \le \lim_{n\to\infty} E_F(\mathcal N^{\otimes n})/n
 = E_C^{(p)}(\mathcal N).
$$
The last identity is [5, Theorem 12; 6, (9)–(10)], for parallel simulation. We do not equate parallel with sequential simulation. This converse uses a measurement chosen for the average input; it need not work simultaneously for all input states.

## Exact evaluation for the symmetric channels

Let $\Pi_j$ project onto the symmetric subspace of $j$ factors and $D_j=\binom{d+j-1}{j}$. A channel isometry for $S_k$ is the inclusion into $B\otimes E=\mathbb C^d\otimes\mathrm{Sym}^{k-1}(\mathbb C^d)$. Take $k,d\ge2$, since $k=1$ is noiseless and $d=1$ is trivial.

The function of the input $\sigma$ giving the output-reference formation cost is concave: it is the infimum over fixed rank-one environment POVMs of $H(B\mid J)$, each concave by conditional entropy concavity and linearity. It is unchanged by local changes $U^{\otimes k}$ since the output and environment transform unitarily. The symmetric representation is irreducible: diagonal phase rotations separate the occupation vectors, and the span of infinitesimal rotations contains the operators transferring one particle from any occupied mode to another (use the complex linear span of skew-Hermitian generators). Thus an invariant subspace containing any occupation vector contains all, and torus projection extracts such a vector from any nonzero invariant subspace.

Twirling independently at every use therefore replaces any joint input by the product of maximally mixed symmetric states, without lowering the cost. The same irreducibility proves
$$
 \Pi_j=D_j\int P_u^{\otimes j}\,du,\qquad P_u=|u\rangle\langle u|
$$
for normalized unitarily invariant measure on the unit sphere.

For the maximizing single-use input, the state on $BE$ is $\Pi_k/D_k$, with $E$ marginal $I_E/D_{k-1}$. A rank-one effect proportional to the transpose of a state $\tau$ gives conditional $B$ state
$$
 \begin{aligned}
 \mathcal T(\tau)
 &=\frac{D_{k-1}}{D_k}\operatorname{Tr}_E[(I\otimes\tau^{\mathsf T})\Pi_k]\\
 &=D_{k-1}\int P_u\operatorname{Tr}(\tau\,\bar P_u^{\otimes(k-1)})\,du
 =\frac{I+(k-1)\tau_1^{\mathsf T}}{d+k-1}.
 \end{aligned}                                                       \tag{3}
$$
Transpose uses a fixed product basis, and $\tau_1$ is the single-particle reduced state. For the last equality, on inputs symmetric on the final $k-1$ factors the symmetrizer is the average of the identity and the $k-1$ swaps of the first factor with another. In the partial trace the identity gives $I$ and each swap gives $\tau_1^{\mathsf T}$; $D_{k-1}/D_k=k/(d+k-1)$.

The integral is a measurement followed by preparation: the effects integrate to the identity on $E$. A finite version follows by convex hull reduction of the $k$-th moment (which also fixes the lower moments). The minimum output entropy is
$$
 h_{d,k}=H\left(\frac{k}{d+k-1},\underbrace{\frac1{d+k-1},\ldots,\frac1{d+k-1}}_{d-1}\right)
$$
by concavity in $\tau_1$, attained on powers of a single vector. This is the right side of (1).

On $n$ uses, an arbitrary joint rank-one effect on the environments gives $\mathcal T^{\otimes n}(\tau)$ for the corresponding normalized transposed effect, by linearity and the uniform environment marginal. The entropy is at least $n h_{d,k}$. Indeed implement the first measurement-preparation channel retaining its classical outcome $Z$. Then
$$
 H(B^n)=H(B_1)+H(B_{2:n}\mid B_1)
 \ge h_{d,k}+H(B_{2:n}\mid Z)
 \ge n h_{d,k}
$$
by processing $Z$ into $B_1$ and induction on the conditional input to the remaining channels. Conversely the product POVM with local effects $D_{k-1}P_u^{\otimes(k-1)}du$ achieves equality, again with a finite version by convex hull reduction. Hence $E_F(S_k^{\otimes n})=n h_{d,k}$ and (1) follows. This is an equality for the cost, not a locking achievability result.

## A zero-rate theorem for predictable copies

Suppose that from the intercepted systems the observer can obtain $B^n C^n$ whose $MB^nK$ marginal agrees with the one for Bob. Write $\dim B_i=d$ and $\dim B_i C_i=D$, fixed. The $C_i$ need not be copies. Allow arbitrary correlations across sites.

Suppose there is a known list of $L$ tests, each specifying at every site $i$ a basis measurement $(P_{ix}^\ell)_x$ of $B_i$ and a POVM $(Q_{ix}^\ell)_x$ on $C_i$ with the same labels. Write
$$
 F_i^\ell=I-\sum_x P_{ix}^\ell\otimes Q_{ix}^\ell
$$
for the mismatch effect. There is a classical choice $T$ of a list index, possibly hidden and correlated with $M,K$ and the state, with
$$
 \delta=\frac1n\sum_i\sum_\ell\Pr(T=\ell)
        \operatorname{Tr}(F_i^\ell\rho_{B_i C_i\mid T=\ell}).
$$
The classical extension need only exist; a typical choice is $T=K$.

**Theorem.** If $\ln L=o(n)$ and $\delta\to0$, any reliable code with sublinear key and $I_{\rm acc}=o(n)$ has rate zero. More precisely for $0<p<1$ put
$$
 q=(1-p)\delta+\frac{D^3}{p}\sqrt{\frac{2\ln L}{n}},\qquad
 w_d(t)=2t\log d+(1+t)h_2(t/(1+t)).
$$
Then
$$
 (1-e)\log m-h_2(e)\le I_{\rm acc}+\log s
       +2np\log d+2n w_d(\min\{1,2\sqrt q\}).                        \tag{4}
$$
Take for example $p=((1+\ln L)/n)^{1/4}$ for large $n$.

### Sampling without an independence assumption on the signals

Sample each position independently with probability $p$. At each sampled site pick a uniformly random member $G$ of a fixed Hilbert–Schmidt orthonormal Hermitian basis of $D\times D$ matrices and measure it, obtaining eigenvalue $v$. Record
$$
 Z_i^\ell=D^2 v\operatorname{Tr}(G F_i^\ell)
$$
for all candidates from this one measurement. Its first-moment operator is $F_i^\ell$ by orthonormal expansion. Also $|Z_i^\ell|\le D^3$ since $\|G\|_\infty\le1$ and $\|F_i^\ell\|_2\le\sqrt D$ in Hilbert–Schmidt norm.

Let $J$ include the sampled set $S$, choices and results. For a fixed candidate $\ell$ compare
$$
 \widehat R_\ell=\frac{1-p}{pn}\sum_{i\in S}Z_i^\ell,\qquad
 R_\ell=\frac1n\sum_{i\notin S}\operatorname{Tr}(F_i^\ell\rho_{B_i C_i\mid J}).
$$
The second expression uses the actual residual state after the observations, averaging over any hidden labels conditional on $J$. We claim
$$
 \mathbb E\max_\ell(R_\ell-\widehat R_\ell)
      \le (D^3/p)\sqrt{2\ln L/n}.                                    \tag{5}
$$

For this one $\ell$, virtually measure the binary mismatch at unsampled sites. Let $X_i$ be that zero-or-one result there, and $-(1-p)Z_i^\ell/p$ at sampled sites. This defines a product POVM, including the sampling coins. Each local outcome is bounded by $b=D^3/p$ in absolute value and its first-moment operator is zero. By the secant bound for the exponential on $[-b,b]$, the local exponential moment operator is bounded by
$\cosh(\lambda b) I\le \exp(\lambda^2 b^2/2) I$.
Tensor the positive moment operators and take expectation on the arbitrary joint state. Since $n(R_\ell-\widehat R_\ell)=\mathbb E[\sum_i X_i\mid J]$, Jensen gives
$$
 \mathbb E\exp\!\big(\lambda n(R_\ell-\widehat R_\ell)\big)
 \le \exp(n\lambda^2 b^2/2).
$$

The marginal law of $J$ is the same for every virtual test. Sum over $\ell$, bound the maximum by this sum after exponentiating, and minimize $(\ln L)/(\lambda n)+\lambda b^2/2$ over $\lambda>0$ (take a limit for $L=1$). This proves (5). The incompatible virtual measurements are not jointly implemented.

Select $\ell_*=\ell_*(J)$ minimizing $\widehat R_\ell$, with a fixed tie rule. Pointwise $\widehat R_{\ell_*}\le\widehat R_T$ even though $T$ is unknown. Unbiasedness conditional on $T$ gives $\mathbb E\widehat R_T=(1-p)\delta$. Thus $\mathbb E R_{\ell_*}\le q$ by (5).

### Information lost by measuring the remaining systems

We use a trace-distance estimate. If a basis on $B_i$ can be predicted by a POVM on $C_i$ with mismatch probability $r$, dephasing $B_i$ in that basis changes the state on $B_i$ and **all systems except** $C_i$ by trace distance at most $\min(1,2\sqrt r)$. Indeed, measure $C_i$, discarding it but retaining a classical guess. In a purification of this flagged state, project onto agreement between the flag and $B_i$. The normalized projected state is at distance $\sqrt r$ from the original for $r<1$. Its reduced state is unchanged by the dephasing after the classical guess is forgotten: the guess was classical and each matching block has one-dimensional support on $B_i$. Use the triangle inequality, contractivity, and the fact that the original reduced state is unchanged by measuring and forgetting $C_i$. At $r=1$ use the trivial bound.

The actual measurement now measures every remaining $B_i$ in the selected basis, giving $X$. Let $B_{\rm rem}$ denote the unsampled systems on Bob's side before this measurement. Discarding the sampled $B_i$ costs at most $2|S|\log d$ in mutual information by the dimension bound on conditional mutual information. Forgetting the sample measurement results leaves the unsampled marginal unchanged given $S$ and the original classical registers. Since $S$ is independent initially,
$$
 I(M;B^n\mid K)\le I(M;J B_{\rm rem}\mid K)+2np\log d.               \tag{6}
$$

At each $J$ dephase unsampled $B_i$ in sequence. The local prediction error $r_i$ for the selected test is unchanged by earlier dephasings on other sites. In the difference of conditional entropies defining $I(M;B_{\rm rem}\mid K,J=j)$, only terms involving $B_i$ change at that step. Specifically use
$$
 H(B_{\rm rem}\mid K)-H(B_{\rm rem}\mid MK)
$$
on the conditional state, expanding each entropy with $B_i$ last. By the estimate just proved including $M,K$ in the retained registers, and Winter's bound [7, Lemma 2], the change is at most $2 w_d(\min(1,2\sqrt{r_i}))$. The function of $r_i$ here is increasing and concave by the formula for $w_d$. Put $r_i=0$ on sampled sites and use Jensen over $J$ and a uniform site. Since $\mathbb E R_{\ell_*}\le q$, the total loss is at most $2n w_d(\min(1,2\sqrt q))$.

After complete dephasing the information equals that of the basis outcomes. Thus in (6) we can replace $J B_{\rm rem}$ by the classical measurement record $Y=(J,X)$ at this additional cost. Finally Fano and data processing give
$$
 (1-e)\log m-h_2(e)\le I(M;B^n\mid K),\qquad
 I(M;Y\mid K)\le I(M;Y)+\log s\le I_{\rm acc}+\log s .
$$
This proves (4). In particular, for reliable codes of positive rate satisfying the hypothesis on $\delta,L,s$, this measurement yields $H(M\mid Y)=o(n)$: indeed $\log m=O(n)$ already by Fano and the output dimension. Markov's inequality applied to $-\log p(M\mid Y)$ gives lists of size $2^{o(n)}$ with success tending to one (choose a threshold growing faster than this conditional entropy but sublinear in $n$). The average posterior total variation then tends to one by testing membership in these lists.

## Consequence for repeated letters

For $S_k$ under strong interception with $k\ge2$, designate one particle per site as $B_i$ and another as $C_i$. Under weak interception with $k\ge3$ use two particles in the environment instead: by the independent within-site permutation symmetries, the first chosen particles have exactly Bob's joint marginal, even for entangled inputs. If for each key the encoding is supported on
$$
 \bigotimes_{i=1}^n \operatorname{span}
 \{\, |u_{ix}\rangle^{\otimes k}: 1\le x\le d\,\}
$$
for a site- and key-dependent orthonormal basis $(u_{ix})_x$, measuring both particles in this basis always agrees. Thus $\delta=0$ and $L=s$. The same proof works when only the mean probability of disagreement tends to zero. This excludes repeating product-basis letters and then applying classical hashing or binning with an overall sublinear key. It does **not** assume all symmetric states have this form. For example the maximally mixed two-particle symmetric state has same-basis disagreement $(d-1)/(d+1)$ in every basis by counting the $d$ equal-letter vectors out of $D_2$. The unrestricted problem remains open here.

## Sources

1. S. Guha, P. Hayden, H. Krovi, S. Lloyd, C. Lupo, J. H. Shapiro, M. Takeoka and M. M. Wilde, [Quantum enigma machines and the locking capacity of a quantum channel](https://arxiv.org/abs/1307.5368v2), Definitions 1–2, Remark 4, Theorems 10–11 and 18, conclusion.
2. L. Yan, [Physics Commons proposal 2373, PC-90228](https://github.com/OpenRSI-Foundation/physics-commons/issues/2373); [QIQCOP Zoo entry](https://qiqc-op.com/problem/op_858a1bd4006b8b49/).
3. A. Winter, [Weak locking capacity of quantum channels can be much larger than private capacity](https://arxiv.org/abs/1403.6361v3), Remark 1, section 4 and final discussion of $S_k$.
4. C. Lupo and S. Lloyd, [Quantum data locking for high-rate private communication](https://arxiv.org/abs/1410.4748v4), sections III–IV and discussion of coherence time.
5. M. Berta, F. G. S. L. Brandão, M. Christandl and S. Wehner, [Entanglement cost of quantum channels](https://arxiv.org/abs/1108.5357v3), Theorem 12.
6. M. M. Wilde, [Entanglement cost and quantum channel simulation](https://arxiv.org/abs/1807.11939v3), (7)–(10).
7. A. Winter, [Tight uniform continuity bounds for quantum entropies: conditional entropy, relative entropy distance and energy constraints](https://arxiv.org/abs/1507.07775v6), Lemma 2.

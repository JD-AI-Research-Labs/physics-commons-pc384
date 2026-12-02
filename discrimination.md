# Finite-use discrimination of two thermal-loss channels

Let \(e_*(N)\) be the infimum of the equal-prior decision error after \(n\ge1\) adaptive uses, with \(N=N_{\rm tot}>0\). Under **each** hypothesis \(i=0,1\), the sum of the mean signal photon numbers entering the \(n\) channel uses must be at most \(N\). Memories, controlled operations and the final two-outcome measurement are unrestricted. Each use has a fresh thermal bath of mean photon number \(\bar n\). This result includes \(0\le\eta_0<\eta_1\le1\).

For integer \(d\ge2\) define the finite semidefinite program \(e_d(E)\) below. All its channel coefficients are finite expressions in \(\eta_i,\bar n\). With the explicit numbers \(\Delta,B\) in (7), the answer obeys

\[
 \boxed{\quad \max\{0,e_d(N+B)-\Delta\}\ \le\ e_*(N)\ \le\ e_d(N).\quad} \tag{1}
\]

The width is at most \(\Delta+B/[2(N+B)]\). For the cutoffs in (8) it tends to zero, giving the **exact value** \(e_*(N)=\lim_{d\to\infty}e_d(N)\). Optimizers of the budget-\(N\) finite programs give a sequence of physically implementable adaptive protocols attaining this limit. No assumption about an optimal probe family is required.

## 1. Physical finite channels and their coefficients

Write \(P_K=\sum_{p=0}^K|p\rangle\langle p|\). The trace-preserving clip on a signal is

\[
 C_K(X)=P_KXP_K+\operatorname{Tr}[(I-P_K)X]\,|0\rangle\langle0|.
\]

Its Kraus operators are \(P_K\) and \(|0\rangle\langle j|\) for \(j>K\). On a correlated memory it acts as \(C_K\otimes\mathrm{id}\). Choose integer input and output cutoffs \(K_k,M_k\ge0\) for round \(k\). The finite signal spaces \(A_k,B_k\) have dimensions \(K_k+1,M_k+1\). Their channel is

\[
 \Lambda_{i,k}=C_{M_k}\circ\mathcal E_{\eta_i,\bar n}\circ\iota_{K_k},
\]

where \(\iota_K\) embeds the allowed number states into the full Fock space. Thus every finite strategy runs on the original device by embedding its inputs and processing each received mode with the clip. This pays exactly the finite strategy's input energy under the corresponding true hypothesis.

For completeness put \(G=1+(1-\eta)\bar n,\ \lambda=\eta/G\). The channel is quantum-limited loss of transmissivity \(\lambda\), followed by quantum-limited amplification of gain \(G\). For the symmetrically ordered characteristic function their cascade scales the argument by \(\sqrt{G\lambda}=\sqrt\eta\) and adds Gaussian noise with exponent coefficient \([G(1-\lambda)+G-1]/2=(1-\eta)(2\bar n+1)/2\), as in the defining thermal beam splitter. [Nair and Gu, equations 25–27](https://arxiv.org/pdf/2306.15256)

To compute the action on the matrix unit \(|p\rangle\langle q|\), first sum over \(\ell=0,\ldots,\min(p,q)\). The resulting matrix unit \(|r\rangle\langle s|\), \(r=p-\ell,\ s=q-\ell\), carries coefficient

\[
 \sqrt{\binom p\ell\binom q\ell}\,
 (1-\lambda)^\ell\lambda^{(p+q)/2-\ell}.
\]

Amplification turns this into \(|r+h\rangle\langle s+h|\) with a further factor

\[
 \sqrt{\binom{r+h}{h}\binom{s+h}{h}}\,
 \frac{(G-1)^h}{G^{1+h+(r+s)/2}} .
\]

Only \(0\le h\le M_k-\max(r,s)\) contributes to the projected low block \(Y=P_{M_k}\mathcal E(|p\rangle\langle q|)P_{M_k}\). Empty sums vanish. The **exact clipped output** is \(Y+(\delta_{pq}-\operatorname{Tr}Y)|0\rangle\langle0|\). This follows from trace preservation and accounts for the entire thermal tail. Powers with zero base and zero exponent equal one. In particular \(\eta=0\) replaces the input with a thermal mode and \(\eta=1\) preserves the input prior to its output clip. [Ivan, Sabapathy and Simon, sections IV–V](https://arxiv.org/pdf/1012.4266)

## 2. Finite adaptive tester program

Use the unnormalized Choi matrix \(J_{i,k}=\sum_{p,q}|p\rangle\langle q|\otimes\Lambda_{i,k}(|p\rangle\langle q|)\) in \(A_k\otimes B_k\). Order all tensor factors chronologically. We absorb the full tester transpose into its variables, so the generalized Born rule is the ordinary trace pairing. Let \(X_k\ge0\) live on \(A_1B_1\cdots A_{k-1}B_{k-1}A_k\), and let \(T_0,T_1\ge0\) live on all \(2n\) factors. Impose

\[
 \operatorname{Tr}X_1=1,\quad
 \operatorname{Tr}_{A_k} X_k=X_{k-1}\otimes I_{B_{k-1}}\quad(2\le k\le n),
 \qquad T_0+T_1=X_n\otimes I_{B_n}. \tag{2}
\]

These are precisely the causality and normalization constraints for an adaptive binary tester. Given finite ports, they also represent strategies originally described using an arbitrary separable memory. Their observable statistics define positive finite port operators by multilinearity and complete positivity, and normalization of the prefixes gives (2). Conversely the tester realization theorem constructs finite memories, an initial preparation, isometries between calls and a final measurement from such operators. The full transpose preserves the recursive constraints and positivity. [Chiribella, D'Ariano and Perinotti, section IV, theorems 11–12](https://arxiv.org/pdf/0904.4483)

Let \(H_k=\sum_{p=0}^{K_k}p|p\rangle\langle p|\). Under hypothesis \(i\), the energy in round \(k\) is the linear functional

\[
 c_{i,k}(X_k)=\operatorname{Tr}\!\left[
 X_k\left(J_{i,1}\otimes\cdots\otimes J_{i,k-1}\otimes H_k^{\,T}\right)\right]. \tag{3}
\]

Indeed, stop the experiment after the \(k\)-th input has been prepared and measure the effect \(H_k/K_k\) on it. The previous \(k-1\) sockets are filled with the indicated channels. The final scalar-valued operation \(\rho\mapsto\operatorname{Tr}(H_k\rho)/K_k\) has Choi matrix \(H_k^T/K_k\). Multiplying its Born probability by \(K_k\) gives (3). For a zero input cutoff the cost is identically zero. At \(k=1\) the tensor product of previous Choi matrices is absent.

Add the two constraints \(\sum_k c_{i,k}(X_k)\le E\), one for each \(i\). With \(J_i=\bigotimes_k J_{i,k}\), the program is

\[
 e_d(E)=\min_{(2),(3)}\ \tfrac12\operatorname{Tr}(T_1J_0+T_0J_1). \tag{4}
\]

Here the subscript \(d\) specifies the cutoffs in (8), or more generally any chosen cutoff list. The feasible set is nonempty and compact because every variable is positive and its trace is bounded by the recursion. For \(E>0\), independent full-rank signal states sufficiently close to vacuum and a fair final coin give strictly positive tester matrices and strict budget inequalities. Primal and dual SDP values coincide. If approximate SDP solutions are used for certified output, a feasible primal objective gives an upper bound for \(e_d(N)\). A feasible dual objective gives a lower bound for \(e_d(N+B)\). The mathematical truncation bound (1) is separate from any numerical optimizer's residuals.

## 3. Uniform control of intermediate measurements and energy

For normalized states write \(D(\rho,\sigma)=\|\rho-\sigma\|_1/2\). Suppose a mode has mean photon number at most \(S\). Its true overflow probability \(q\) is at most \(p=\min(1,S/(K+1))\). For any memory,

\[
 D\big(\rho,(C_K\otimes\mathrm{id})(\rho)\big)
 \le g(S,K),\qquad g(S,K)=\min(1,\sqrt p+p/2). \tag{5}
\]

To see this, purify the state and project its signal part onto \(P_K\). If the two purification vectors are \(v,w=P_Kv\), then \(\|v-w\|=\sqrt q\). The trace norm difference of their rank-one operators is at most \((\|v\|+\|w\|)\|v-w\|\le2\sqrt q\). The vacuum return is positive with trace \(q\). Tracing out the purifying space and dividing by two proves (5). In particular the disturbance estimate includes coherences between retained and rejected photon numbers.

Take an arbitrary full strategy feasible at \(N\) and insert \(C_{K_k}\) immediately before each physical channel and \(C_{M_k}\) immediately after it. Use its original controls on the embedded finite outputs. For the unmodified strategy every input has mean at most \(N\) under either hypothesis. Every output has mean \(\eta_i S+(1-\eta_i)\bar n\le S_{\rm out}=\max(N,\bar n)\), because the fresh thermal bath has zero displacement. Define

\[
 D_0=0,\qquad
 D_j=\sum_{k=1}^j\left[g(N,K_k)+g(S_{\rm out},M_k)\right]. \tag{6}
\]

Under each hypothesis the half trace distance after the \(j\)-th clipped output is bounded by \(D_j\). For each insertion, first propagate the difference of the previous states through the modified step by contractivity. The new additive cost is the disturbance of the **original** ideal state at that insertion, covered by (5). Iterating this triangle inequality uses only energies of ideal histories. In particular it remains valid when earlier clips have changed the later preparation coherently. A final decision differs in probability by at most \(\Delta=D_n\). The same bound holds for the equal-prior error.

Before the \(k\)-th input clip, the actual input and memory are within \(D_{k-1}\) of the ideal ones, because the common preparing operation is trace-distance contractive. The energy physically paid after the clip equals the expectation, *before* that clip, of the bounded observable \(P_{K_k}\hat nP_{K_k}\) with spectrum in \([0,K_k]\). Its expectation can exceed the ideal expectation of that bounded observable by at most \(K_kD_{k-1}\). The ideal bounded expectation is at most its own full input energy. Summing under each hypothesis gives a common bound \(N+B\), where

\[
 \boxed{\displaystyle \Delta=D_n,\qquad B=\sum_{k=1}^n K_kD_{k-1}.} \tag{7}
\]

The clipped strategy thus furnishes a feasible tester at \(N+B\) with error at most the original error plus \(\Delta\). Taking the infimum over original strategies gives the lower bound in (1). Implementing a budget-\(N\) optimal finite tester gives the upper bound. To control the interval width, mix an optimal finite strategy at \(N+B\) with the vacuum strategy that ignores its outputs and guesses by fair coin. Use the former with probability \(N/(N+B)\). This satisfies both budgets at \(N\) and increases the error by at most \(B/[2(N+B)]\). Consequently one may also use only the budget-\(N\) program and subtract \(\Delta+B/[2(N+B)]\) from its optimum for a converse.

## 4. Explicit growth and attaining sequence

For integer \(d\ge2\) take

\[
 K_k=M_k=d^{a_k},\qquad a_k=3^{\,n-k}. \tag{8}
\]

The earlier cutoffs are larger. Set \(C=\tfrac32(\sqrt N+\sqrt{S_{\rm out}})\). From (5), \(g(S,K)\le\tfrac32\sqrt{S/(K+1)}\). Thus \(\Delta\le n C d^{-1/2}\). For \(i<k\), \(a_i\ge3a_k\) implies \(d^{a_k-a_i/2}\le d^{-1/2}\). Applying this bound to every earlier term of \(K_kD_{k-1}\) gives \(B\le Cn(n-1)d^{-1/2}/2\). Hence for fixed \(n,N,\bar n\) the uniform error bound is

\[
 0\le e_d(N)-e_*(N)\le
 C\left[n+\frac{n(n-1)}{4N}\right]d^{-1/2}.
\]

The sharper finite-\(d\) expression is (6)–(7) and (1), with the trivial prior interval \(0\le e_*\le1/2\). The full tester matrix dimension grows as \(\prod_k(K_k+1)(M_k+1)=O_n(d^{3^n-1})\). This construction certifies convergence and yields a physical sequence via tester realization. Its worst-case size can exceed practical solver memory.

As an independent boundary check, vacuum probing gives thermal output mean \(\mu_i=(1-\eta_i)\bar n\). The total photon count after \(n\) such probes has probability \(b_i(s)=\binom{s+n-1}{n-1}\mu_i^s/(1+\mu_i)^{s+n}\). Each output number string with the same total has the same likelihood. The likelihood decision therefore attains \(\tfrac12\sum_{s\ge0}\min(b_0(s),b_1(s))\). At \(N=0\) every signal mode must have the pure vacuum marginal under each hypothesis and separates from the memory. The final state is consequently a common processing of these \(n\) independent thermal outputs, so this boundary value is exact. When \(\eta_1=1\) it simplifies for vacuum probing to \([2(1+\mu_0)^n]^{-1}\).

For a small **positive** budget a full-space numerical bracket also follows without a solver. Insert the vacuum-replacement clip before every channel call and keep every output. The resulting experiment can be run by processing independent vacuum-probe outputs and has error at least the optimal vacuum error. By (5), Cauchy–Schwarz and the individual hypothesis budget, the error changes by at most $\sqrt{nN}+N/2$. For $n=2$, $\bar n=1$, $(\eta_0,\eta_1)=(1/4,3/4)$ the vacuum likelihood ratio at total count $s$ is $(5/7)^2(15/7)^s$, so the decision changes after zero photons. The vacuum error is $[(4/7)^2+1-(4/5)^2]/2=841/2450$. At $N=1/20000$ the full adaptive optimum therefore lies between $841/2450-401/40000$ and $841/2450$. This particular bracket is an elementary illustration of the intermediate-clip estimate.

Huang, Lami, Singh and Wilde's energy-constrained divergence bounds concern asymmetric error exponents and include bosonic dephasing and loss-dephasing examples. Here (1) brackets the fixed-\(n\) symmetric Bayes optimum for thermal attenuation with two hypothesis-specific adaptive energy constraints. [Primary paper](https://arxiv.org/abs/2603.19911)

# Direct prime-core falsification tests — 2026-12-11

## Target and result

The original target is still D_P(I)=W+o(X^beta/log X), for X=10^m, I=[aX,(a+1)X), w(n)=(-1)^(s(n)+1), W=(33/8) sum_{(n,330)=1,n in I} w(n)/log n. The existing two-sided proxy v0 from MULTISCALE_PRIME_REDUCTION.md and the centered Type II criterion from SECOND_ORDER_AUDIT.md are the objects tested, not a substitute conjecture. **No new asymptotic prime bound was proved.**

## Exact finite degeneration of the proxy

Write T=10^h, Y=X/T, Z=X/T^2, n=bY+Tu+r, t=(-1)^s, c_j=(11/Z) sum_{u<Z,u mod11=j}t(u), v0=-t(b)t(r)c_(u mod11) on units mod10. If m=2h+1, Z=10, so each used residue contains precisely one digit u. Then c_u=(11/10)t(u), and v0(n)=(11/10)w(n) exactly on units. Consequently E=(w-v0)log X/log n=-(1/10)w log X/log n. The centered matrix norm is exactly one tenth of the uncentered norm, and every centered contraction is -1/10 of its uncentered value, independently of primes. This is a finite over-centering artifact, not asymptotic evidence. The prescribed h~c sqrt(log X) gives m-2h tending to infinity, so this is not a counterexample to the asymptotic proxy theorem.

## Direct enumeration of actual prime error

A fresh local Boolean sieve to 100,000,000 (5,761,455 primes) and explicit prime proxy evaluation gave the following maxima across all nine leading blocks, normalized by X^beta/log X. D is the actual signed prime count, P_h=sum_{p in I}v0(p). The exact decomposition D-W=(D-P_h)+(P_h-W) was checked for every block/h; maxima can occur at different blocks.

|m|h|target error max|centered prime error max|proxy error max|
|---|---|---|---|---|
|4|1|.1482857176|.1205186258|.0890103908|
|5|1|.0895036606|.0707591476|.0294557582|
|5|2|.0895036606|.0228483502|.1123520108|
|6|1|.0464424992|.0500632155|.0105935763|
|6|2|.0464424992|.0401217111|.0231264722|
|7|1|.0338016995|.0349297153|.0041246460|
|7|2|.0338016995|.0298192819|.0076171201|

The m=5,h=2 case is exactly degenerate: a smaller centered prime residual accompanies a larger proxy-to-wheel error. Excluding that case from evidence of actual arithmetic cancellation is mandatory. The finite target errors decline here, but this is not an asymptotic estimate.

## Actual arithmetic coefficient directions versus matched null

All entries on each selected product support were evaluated: d in [D,2D), k in the full interval permitting dk in I, both coprime to10, mask dk in I. D=round(X^(1/3)), round(X^.4), round(X^.5); a=1,5,9 and h=1,2 when allowed; at m=7 restrict to a=1,9 and first two D scales for cost. 53 configurations, 11,098,348 supported entries counted with repetition across configurations, 6,784 direct sampled digit/proxy comparisons, 2,048 exact truncated Möbius-convolution coefficient checks. 9 configurations have single-middle-digit degeneration. The matrix norm is numerical, computed from the full smaller Gram matrix eigenspectrum; not interval certified.

Two contractions: (i) actual (mu_z*mu_z)(d), (1*log)(k)=tau(k)log(k)/2 from the order-two Heath-Brown identity, z=ceil(sqrt(10X)); this is one grouping, not the full dyadic Heath-Brown decomposition. (ii) actual cofactor weights m_11(d), 1_{k prime,k>z} log k, d>1, direct product enumeration confirmed the raw contraction (1,475,174 pairs counted with repetition). The fixed diagnostic cutoff 11 is not the asymptotic D=X^delta. The centered cofactor contraction is not the entire uncentered composite remainder.

Null: each independent sign multiplies |E(dk)|, preserving the support and all entry magnitudes; one fixed seeded null per configuration, not a statistical significance test. Its exact variance for a fixed coefficient direction (u,v) is sum u_d^2 v_k^2 |E(dk)|^2. The observed signed contraction is divided by the square root of that variance only as a diagnostic; no distribution assumption about primes or the deterministic matrices.

|m|configurations|supported entries|norm/null range|max norm/X^(beta-.5)|
|---|---|---|---|---|
|4|9|9980|.98150–1.10275|.4071972|
|5|18|202544|.99591–1.11536|.5037104|
|6|18|2001108|.99186–1.08811|.5195868|
|7|8|8884716|.99675–1.01069|.5219950|

For the matched series (h=1, a=1,9, D~X^(1/3) or X^.4), the maxima of norm/X^(beta-.5) are .4071972,.5037104,.5195868,.5219950. Actual centered HB contraction divided by X^beta (absolute maximum) is .8715309,.6292647,.2162317,.3064492. The actual centered cofactor contraction max is .0214989,.0389557,.0116476,.00456595. These are not monotone for HB, and the sampled cofactor blocks do not cover the full remainder. Maximum absolute Gram row-sum bound (square root) / true numerical norm in that matched series: 1.25975,1.28081,1.42511,1.60178. Taking absolute values of Gram entries loses cancellation; it is not an adequate numerical substitute for the signed norm. None of these diagnostics proves the required log^(-9) norm saving or a bound for the actual prime residual. The nondegenerate h=1,2 are fixed finite h, not an asymptotic sequence.

## Structural norm lower bound

For a=1 and D~X^(1/3) choose a subrectangle d in [D,1.1D], k in [X/D,1.1X/D], restricted to units. Every product belongs to [X,2X) up to harmless integer rounding. In the actual asymptotic proxy regime Z->infinity, |v0|=O(Z^(beta-1))=o(1) from the established digital bound, and log X/log(dk) is bounded below. Thus every supported entry has absolute value bounded below. A single row contains >>X^(2/3) columns, so the operator norm is >>X^(1/3). This rules out a uniform power-saving upper bound O(X^(beta-1/2-epsilon)) with epsilon>beta-5/6=.00897334049... on the required range. It does NOT falsify the sufficient logarithmic norm bound. This is an elementary sanity check, not a claimed novel theorem.

## Literature boundary and next decision

Martin-Mauduit-Rivat, Acta Arithmetica 165 (2014), 11–45, DOI 10.4064/aa165-1-2, https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/en/165/1/83070/theoreme-des-nombres-premiers-pour-les-fonctions-digitales, studies Lambda twisted by digital and linear phases. Lehmann's explicit surjectivity preprint https://arxiv.org/abs/2606.04677 addresses explicit Type I/II bounds; its abstract and bibliographic record were inspected, not the full proof here. Neither source has been established to imply the specific signed secondary remainder. No priority claim or independent external review.

The central next research test must use the actual full order-two coefficients and the centered Type I subtraction, rather than deriving more wheel corollaries or reading finite spectral norms as proof. The actual prime error must be measured together with the proxy error. The latest tests were executed locally, not by a new GitHub Actions run. Preserve the earlier evidence and mark the single-middle-digit cases as degenerate, not failed theorems.

# Strict stability and a local upper bound

Use the constants, charges, and units of PC-177, `tests/verifier/statement.md`. All input decimals denote exact rationals. Write $B=\mu_B$, $l=\mu_e$, $D=\pi^2 h^3$, and $r=a/3$. Subscripts 3 and 2 distinguish the uds and ud phases.

## Equations used for certification

For a species of degeneracy $g$, let $F=\sqrt{k^2+M^2}$, $n=gk^3/(6D)$, and $L=\log((k+F)/M)$. Differentiating the gas integral at fixed density and integrating in momentum gives

$$
 A=\partial_M\mathcal E=\frac{gM}{4D}(kF-M^2L),\qquad
 4\mathcal E=3nF+MA.
$$

The second identity follows by integrating the derivative of $p^3\sqrt{p^2+M^2}$. At fixed mass, $\partial_n\mathcal E=F$ and $\partial_n A=M/F$. Homogeneity of $A$ of degree three in $(k,M)$ then gives $\partial_M A=3(A/M-n/F)$ at fixed density. Thus for $U=C_i n^{-r}$, $M=m_i+U$, $M'=-rU/n$,

$$
 \mu=F+M'A,\qquad
 H=\frac{k^2}{3nF}+\frac{2MM'}F-\frac{(r+1)M'A}n
       +3(M')^2(A/M-n/F).
$$

Here $g=6$ and $k=(Dn)^{1/3}$. For the lepton use $g=2$, $M=m_e$, $k=\sqrt{l^2-m_e^2}$, $F=|l|$, net density $\operatorname{sgn}(l)n$, and susceptibility $|l|k/D$. The boxes lie strictly on the positron side for uds and the electron side for ud. In both phases the lepton energy is positive.

For each phase take the residual vector

$$
 f=((\mu_i+q_i l-B/3)_i,\ Q,\ \epsilon-Bn_B).
$$

Its zeros are precisely the required equilibria since $P=Bn_B-lQ-\epsilon$. In particular $e^0=B$. Put $T=\sum 1/H_i$, $V=\sum q_i/H_i$, $W=\chi_e+\sum q_i^2/H_i$. Differentiating neutrality gives $dl/dB=V/(3W)$, hence $S=(T-V^2/W)/9$ and $s=c_s^2/c^2=n_B/(BS)$. The calculation checks positive densities, stiffnesses and neutral responses.

## Validated calculation

`verify.py` evaluates these formulas with real intervals and first derivatives propagated by the product and chain rules. Decimal arithmetic uses 65 significant digits. Each rounded endpoint operation is widened to the adjacent representable value in the outward direction; this also covers the correctly rounded square root, logarithm and exponential. Negation is exact. The identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows by tangent addition with the angle in the first quadrant. Each arctangent uses 60 terms of its alternating series with the first omitted positive term bounding the tail.

For a square system $G$ on a box centered at $z$ with radii $d_i>0$, let $J$ enclose its Jacobian throughout. A numerical inverse of the midpoint supplies a fixed decimal matrix $R$. No accuracy assumption on this inverse is needed. With $E=I-RJ$, define $b_i=\sum_j\sup|E_{ij}|d_j$. The checks are

$$
 \sup|(RG(z))_i|+b_i<d_i,\qquad \rho=\max_i b_i/d_i<1.
$$

By integrating the derivative on line segments, $x\mapsto x-RG(x)$ maps the box strictly inside itself and contracts in $\|x\|_d=\max_i|x_i|/d_i$. Moreover $RJ_*$ is invertible for every matrix $J_*\in J$ by the geometric series, so $R$ is invertible. The unique fixed point is a zero of $G$.

Apply this first to each $f$ at the submitted parameters, using the supplied centers with density radii $10^{-27}$ and potential radii $10^{-24}$. Contraction factors are below $4\times10^{-26}$ and $9\times10^{-26}$, respectively. Evaluation on the entire boxes yields

$$
 930-B_3>1.33\times10^{-11},\quad B_2-930>1.47\times10^{-11}
 \quad(\mathrm{MeV}),\qquad 0<s_3<1-2.22\times10^{-13}.
$$

In particular the branch separation exceeds $2.80\times10^{-11}$ MeV. The reporting rule gives $\lfloor10^4\alpha\rfloor/10^4=1.1359$.

## Local supremum

Order the unknowns as $(a,C_{ud},\alpha,n_{u3},n_{d3},n_{s3},l_3,B_3,n_{u2},n_{d2},l_2,B_2)$. Define

$$
 G=(f_3,f_2,B_3-930,B_3-B_2,s_3-1).
$$

Let $z$ be `trace/corner.json` and $w=(1,10,0.1,0.2,0.2,0.2,50,100,0.2,0.2,50,100)$. The neighborhood is the closed box $|x_i-z_i|\le10^{-4}w_i$. It contains the submitted roots. The contraction test succeeds here with $\rho<0.158$, and also in the concentric box of radii $10^{-27}w_i$ with $\rho<1.58\times10^{-24}$. Thus the unique crossing $x_*$ has

$$
 1.13597246967078125482871493 < \alpha_* < 1.13597246967078125482871494.
$$

To distinguish an upper bound from a mere intersection, consider any matrix $J_*$ in the larger Jacobian enclosure. For each of the last three coordinate vectors $e_j$, the geometric series for $J_*^{-1}=(I-(I-RJ_*))^{-1}R$ gives

$$
 |(J_*^{-1}-R)_{\alpha j}|\le d_\alpha\frac{\rho}{1-\rho}\|Re_j\|_d.
$$

Subtracting these errors from the corresponding entries of $R$ gives respective lower bounds **0.00036, 0.0149, 0.920**. For any feasible point in the box, choose $J_*$ to be the average Jacobian along the segment from the crossing to that point. Then $x-x_*=J_*^{-1}G(x)$. Only the last three residuals contribute and all are negative. Consequently $\alpha<\alpha_*$.

Conversely, invertibility at the interior crossing gives a local inverse. Prescribe the first nine residuals to be zero and the last three to be $(-t,-2t,-t)$ for sufficiently small positive $t$ in the stated units. The resulting equilibria have $B_3=930-t$, $B_2=930+t$, and $s_3=1-t$, and approach the crossing. Therefore $\alpha_*$ is the local supremum for continuous parameters. On the allowed decimal grid the submitted α attains the local maximum. The argument makes no exclusion outside this joint box.

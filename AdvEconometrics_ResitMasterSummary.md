# Advanced Econometrics — Resit Master Summary
### One mental map: SUR → SEM → VAR/Cointegration → Duration

This document is built from: your five topic slide decks, your previous chat's worked intuition, your failed exam (all four questions), and the lecturer review sheet. Its job is not to repeat formulas — it's to give you the **diagnostic reflex**: when you read a question, what do you look for, what does that tell you, and which tool follows automatically.

---

## PART 0 — The one skeleton everything is built on

Almost every estimation question in this course (SUR, SEM, GMM) is the same object:

$$\hat\theta = (\text{bread})^{-1}(\text{filling}) = \left(\sum \text{stuff}'\text{stuff}\right)^{-1}\left(\sum \text{stuff}'\text{outcome}\right)$$

and every "is it consistent / is it efficient" question reduces to two separate ladders:

**Consistency ladder** — needs only a moment/orthogonality condition to hold in the population:
- OLS-type: $E(x_i'u_i)=0$
- GLS/IV/GMM-type (any transformed or instrumented version): $E(x_i \otimes u_i)=0$ or $E(z_i'u_i)=0$

**Efficiency ladder** — needs one *extra* assumption on top of consistency, always about the error covariance structure not depending on X:
- $E(u_iu_i'\mid x_i) = \Omega$ (homoskedasticity of the *system* error, conditional on X)

**Why this split matters (this is literally your exam Q1b):** consistency only requires regressors and errors to be uncorrelated. Efficiency requires that the *shape* of the error covariance ($\Omega$) is fully known/constant — nothing systematically left over that varies with X. If that's false, GLS/FGLS is still consistent, just no longer the efficiency champion, and its naive variance formula is wrong (you'd need a robust sandwich instead).

This single ladder explains SOLS→SGLS→FGLS, 2SLS→3SLS→GMM, and even (loosely) OLS→GLS in a single-equation world. Every time you see "is estimator A more efficient than B," you are checking: *does this extra homoskedasticity-type condition hold?*

**The universal test-statistic template** (this is asked constantly — Q1c in your failed exam, Q8/Q9 in the review):
1. Get $\hat\theta$ and its (robust) variance $\hat V$.
2. $t = \dfrac{\hat\theta_j - c}{se(\hat\theta_j)}$ for a single coefficient, $se = \sqrt{[\hat V]_{jj}}$; under $H_0$, $t \to_d N(0,1)$; reject if $|t| > \Phi^{-1}(1-\alpha/2)$.
3. For joint/linear restrictions $R\theta = r$: **Wald test** $W = (R\hat\theta - r)'[R\hat V R']^{-1}(R\hat\theta - r) \to_d \chi^2_{J}$, $J$ = number of restrictions.
4. Always state the residual formula explicitly if asked: $\hat u_i = y_i - x_i\hat\beta$ (this was a scored sub-point you should never skip).

Keep this "compute $\hat\theta$ → get robust $\hat V$ → t or Wald → compare to critical value" loop in your head — it is asked for **every** estimator in this course (SOLS, SFGLS, GMM per review Q7–Q9).

---

## PART 1 — SUR (System of seemingly unrelated / simultaneous-looking regressions, but NOT simultaneous)

**When you see this:** multiple equations, each with its own dependent variable, regressors on the right-hand side are **not** other equations' dependent variables (no simultaneity), but the errors across equations may be correlated (same household, same time period, etc.).

**Step 1 — matrix form (review Q1, your exam 1a).** Stack per unit $i$:
$$y_i = X_i\beta + u_i, \quad i=1,\dots,N$$
$y_i$ is $G\times 1$ (one row per equation), $X_i$ is block-diagonal with each equation's regressors, $u_i$ is $G\times 1$. **Drill:** practice writing this block-diagonal $X_i$ mechanically for a 2- or 3-equation system — this is a free 5 points if done cleanly.

**Step 2 — which estimator? (review Q2–Q6, your exam 1b)**

| Estimator | Consistency needs | Efficiency needs | Notes |
|---|---|---|---|
| SOLS | $E(x_i'u_i)=0$ (SOLS.A1), $E(x_i'x_i)$ nonsingular (SOLS.A2) | — (SOLS is never the efficient one unless special cases below) | = equation-by-equation OLS **if no cross-equation restrictions on $\beta$** |
| SGLS/SFGLS | $E(x_i\otimes u_i)=0$ — **stronger** than SOLS's condition | SGLS.A3: $E(u_iu_i'\mid x_i)=\Omega$ | FGLS = GLS with $\hat\Omega$ plugged in from SOLS residuals |

**Why SGLS needs a stronger condition than SOLS (this is your exam's exact 1b trap):** SOLS only needs *within-equation* orthogonality, e.g. $E(x_{i1}'u_{i1})=0$. But SGLS/FGLS transforms the data by $\Omega^{-1}$, mixing regressors across equations, so you need the *combined* regressor block orthogonal to *each* error: $E(x_{i1}'u_{i1})=0$ is not enough if, say, $E[(x_{i1}+x_{i2})'u_{i1}]\neq 0$.

**When is SOLS = equation-by-equation OLS? (Q3)** Always, *unless* there are cross-equation restrictions on $\beta$ (shared coefficients across equations) — then system OLS can impose those and plain OLS cannot.

**When is FGLS = SOLS? (Q4, and your slide's "two general rules")**
1. $\Omega$ is scalar (homoscedastic, zero cross-equation correlation) — equations are truly unrelated, or
2. All equations share identical regressors $x_{i1}=x_{i2}=\dots=x_{iG}$.
General rule: efficiency gain from FGLS grows with (a) more cross-equation error correlation, (b) less correlation between the different equations' regressors.

**When do SOLS/SFGLS fail? (Q5)** When $E(x_i'u_i)\neq 0$ — e.g. a regressor is endogenous (measurement error, simultaneity, omitted variables). Then you need instruments → system IV/GMM.

**Step 3 — formulas to know by heart (review Q7, your exam scored this at 5/5):**
$$\hat\beta_{SOLS} = \left(\sum_i X_i'X_i\right)^{-1}\left(\sum_i X_i'y_i\right), \qquad
\hat V_{SOLS} = \left(\sum X_i'X_i\right)^{-1}\left(\sum X_i'\hat u_i\hat u_i'X_i\right)\left(\sum X_i'X_i\right)^{-1}$$
with $\hat u_i = y_i - X_i\hat\beta_{SOLS}$.

**Step 4 — testing (review Q8, your exam Q1c: you scored only 7/15 here — this is a known weak spot).**
Full procedure: state $\hat\beta$, state its robust variance formula, define the residual, build the $t$-stat (sign-preserving: $t=(\hat\beta_j-c)/se(\hat\beta_j)$), state the asymptotic distribution under $H_0$, state the rejection rule with critical value $\Phi^{-1}(1-\alpha/2)$. **Do not skip any of these five sub-steps — each one is separately graded.**

**System GMM (review Q6, when do system-GMM and equation-by-equation GMM coincide?):**
- All equations exactly identified → weighting matrix choice doesn't matter → system GMM = eq-by-eq GMM = SIV.
- Some equation overidentified, but $E(u_{ig}u_{ih}z_{ig}z_{ih}')=0$ for all $g\neq h$ (errors truly unrelated across equations even though overidentified) → efficient eq-by-eq GMM = efficient system GMM.
- Otherwise (overidentified **and** cross-equation error correlation) → system GMM strictly more efficient; this is the case worth stating explicitly if asked "when does going system genuinely help."

---

## PART 2 — SEM (Simultaneous Equations Models)

**When you see this:** dependent variables appear as regressors *in each other's* equations (true simultaneity — e.g. price and quantity in supply/demand). This breaks $E(x_i'u_i)=0$ automatically, so SOLS/SGLS are inconsistent by construction. This is the single biggest conceptual difference from Part 1: **SEM starts precisely where SUR estimation breaks down.**

**Step 1 — structural vs reduced form.** Structural matrix form (your exam 2a):
$$y_i\Gamma + z_i\Delta + e_i = 0$$
$y$ = endogenous variables, $z$ = exogenous, $\Gamma$ has $-1$ on the diagonal (normalization). Reduced form solves for $y$ in terms of only exogenous variables + errors — estimable by OLS, but not economically interpretable. **Identification** is the bridge: can you recover the (interpretable) structural parameters from the (estimable) reduced-form parameters?

**Step 2 — definitions (review Q10):**
- **Under-identified:** structural params cannot be solved from reduced-form params.
- **Exactly identified:** unique solution exists.
- **Over-identified:** more than one way to solve for them (more restrictions than strictly needed).

**Step 3 — three types of restrictions used to achieve identification (review Q11):**
1. **Exclusion/coefficient restrictions** — some variables excluded from an equation (coefficient set to 0). Most common type.
2. **Cross-equation coefficient restrictions** (e.g. equality across equations).
3. **Covariance restrictions** — e.g. assuming $cov(u_1,u_2)=0$, which gives you one extra piece of identifying information without touching coefficients. Case II in your rank-condition slides handles this by stacking $\begin{bmatrix}R_1B\\ \Omega_{S_1}\end{bmatrix}$.

**Step 4 — order and rank condition, the mechanical procedure (review Q12; this is where you lost 12/12 on 2b — treat this as your highest-leverage fix):**

1. Normalize: set one coefficient in $\gamma_1$ (on the LHS endogenous variable) to $-1$.
2. Build $R_1$: the $J_1\times(G+M)$ matrix such that $R_1\beta_1 = 0$ encodes every restriction on equation 1 (each excluded variable = one row, a 1 in that variable's column).
3. **Order condition (necessary only):** count $J_1$ vs. $G-1$.
   - $J_1 < G-1$ → not identified, stop.
   - $J_1 = G-1$ → possibly exactly identified.
   - $J_1 > G-1$ → possibly over-identified.
4. **Rank condition (necessary AND sufficient):** compute $R_1B$ where $B=[\beta_1,\dots,\beta_G]$ is the *full* matrix of structural coefficients across *all* equations (including the zeros). Check $\text{rank}(R_1B) = G-1$.

**Why the order condition alone is not enough — the intuition to say out loud:** the order condition just *counts* whether you have enough restrictions in principle. The rank condition checks those restrictions are actually *informative* — i.e., no alternative linear transformation of the system could produce observationally identical data. Two equations can pass the counting test and still fail the rank test if the relevant restricted columns are proportional (linearly dependent) — this is exactly the $\beta_{11}\beta_{34} \neq \beta_{31}\beta_{14}$ style condition your exam gave you: it's handing you the non-proportionality fact you need to *evaluate* the rank, not just note.

**Concrete drill you must be able to do cold:** given the restriction rows, physically extract the submatrix $R_1B$ from the full $B$ matrix (row = restriction, column = each equation's coefficient vector; the equation's own column is automatically zero by construction) and compute its rank by hand. This is the mechanical step that was graded 0/12 last time — practice on 2–3 different systems until it's automatic.

**Step 5 — estimation, which is just SUR/IV machinery reapplied (review Q13):**
- **2SLS** (single equation): identical mechanics to plain IV. Stage 1: regress the endogenous RHS variable(s) on *all* exogenous variables in the system (not just this equation's — more instruments available). Stage 2: regress $y_g$ on the fitted values + exogenous regressors. Consistent, but not efficient (ignores cross-equation error correlation) — the SEM analogue of SOLS.
- **3SLS** = FGLS logic bolted onto 2SLS: (1) 2SLS eq-by-eq → residuals, (2) estimate $\hat\Omega$ from those residuals, (3) GLS-reweight the IV-transformed system by $\hat\Omega^{-1}$. This is 3SLS as a GMM estimator with $W = (N^{-1}\sum Z_i'\hat\Omega Z_i)^{-1}$, versus optimal GMM's $W=(N^{-1}\sum Z_i'\hat u_i\hat u_i'Z_i)^{-1}$.
- **When are 2SLS and 3SLS numerically identical?**
  1. Every equation exactly identified (choice of $W$ irrelevant).
  2. $\Omega$ diagonal (equations truly unrelated), regardless of over-identification.
  3. One equation overidentified, all others exactly identified → that equation's 2SLS = 3SLS.
- **3SLS vs GMM:** if errors are homoskedastic (SGLS.A3-type condition), 3SLS is asymptotically as efficient as GMM. If not, GMM is more efficient asymptotically but has worse finite-sample behavior — in practice 3SLS is often preferred with small samples.

---

## PART 3 — Multivariate time series (VAR)

**The throughline to hold onto:** stationarity (eigenvalues of the companion matrix inside the unit circle) is the *load-bearing* assumption. Everything downstream — consistent/asymptotically normal estimation, forecast MSE convergence, information-criterion order selection — is only valid because of it. Always check stationarity first, mentally, before doing anything else with a VAR.

**Step 1 — companion form and stationarity (review: formula required; your exam 3a).**
Stack $Y_t = (y_t', y_{t-1}')'$, write $Y_t = FY_{t-1}+U_t$. Stationarity check: build $M(z) = I - A_1z - A_2z^2$ (etc.), solve $\det(M(z))=0$, and require **all roots $z$ satisfy $|z|>1$** (equivalently, eigenvalues of the companion matrix $F$ lie inside the unit circle).

**Step 2 — estimation & properties (review: formula required).** Each equation of a VAR($p$) can be estimated by OLS equation-by-equation (this is consistent and — because the same regressors appear in every equation — is *automatically* as efficient as GLS; recall Part 1's Rule 2: identical regressors ⇒ SOLS = SGLS). Under stationarity + white noise errors, $\hat B \to_d$ asymptotically normal.

**Step 3 — lag order selection (review: formula NOT required, but know the tradeoff — this is your exam's 4b, scored 4/5).**
AIC/FPE vs. BIC/HQ differ in **penalty strength**: AIC's penalty doesn't grow with $T$, so it is *not consistent* for the true lag order (positive asymptotic probability of overselecting) but is efficient for minimizing forecast MSE. BIC's penalty grows with $T$, making it *consistent* for recovering the true order asymptotically, but harsher in finite samples (can underselect). Different optimality criteria (prediction accuracy vs. true-order recovery) → systematically different picks. **State this reasoning explicitly whenever asked "why do AIC/FPE and BIC/HQ disagree."**

**Step 4 — autocorrelation testing (idea only).** Portmanteau/Ljung-Box-type test on $E(u_tu_{t-i}')=0$ — checks whether the white-noise assumption that validated your estimation actually held.

**Step 5 — optimal forecast & Granger causality (review: formula required for both; your exam 3c/3d).**
- MSE-optimal $h$-step forecast is the conditional expectation $E[y_{T+h}\mid\mathcal F_T]$, which requires $u_t$ to be a **martingale difference sequence (MDS)**: $E[u_{T+1}\mid\mathcal F_T]=0$. Then $\hat y_{T+1\mid T} = A_1y_T + A_2y_{T-1}$ etc. — the AR coefficients applied directly, because the error term's conditional expectation vanishes.
- **Granger causality definition:** $x$ Granger-causes $y$ if using $x$'s history *lowers* the forecast MSE of $y$ relative to excluding it. This is a forecasting-ability statement, **not** true causality.
- **Bivariate VAR intuition:** $y_2$ fails to Granger-cause $y_1$ iff all lag matrices $A_1,\dots,A_p$ are lower-triangular (the $(1,2)$ entries are zero for every lag).
- **This is literally a coefficient restriction — same machinery as SEM identification's $R\beta=0$!** Test via Wald:
$$W = (R\,\text{vec}(\hat B) - r)'\big[R(\widehat{var}(\text{vec}(\hat B)))R'\big]^{-1}(R\,\text{vec}(\hat B)-r) \to_d \chi^2_J$$
and the finite-sample-corrected version $\tilde F = W/J \sim F(J, T-Kp-1)$.

**Step 6 — impulse response (review: formula required; your exam 3e/3f, weak point):**
- Cholesky decomposition: choose lower-triangular $P$ with $\Sigma_u = PP'$ to orthogonalize correlated reduced-form shocks. For a $2\times2$: $P=\begin{bmatrix}a&0\\b&c\end{bmatrix}$, $a=\sqrt{\sigma_{11}}$, $b=\sigma_{21}/a$, $c=\sqrt{\sigma_{22}-b^2}$.
- Impulse response on impact to a one-sd shock $\varepsilon_0=(0,1)'$: $u_0 = P\varepsilon_0$ — literally the second column of $P$.
- **Key distinction you must state explicitly (this cost you points):** a zero impact response does **not** rule out Granger causality. Impact IRF is about *contemporaneous* transmission; Granger causality is about *lagged, dynamic* predictive content propagating through $A_1, A_2,\dots$ over time. Different questions, different objects — always say why, not just that they differ.
- **Ordering critique:** Cholesky IRFs depend on the (arbitrary) variable ordering, since the "first" variable gets contemporaneous effects on everyone else but not vice versa. Addressed via economic-theory-justified ordering or robustness checks across orderings.

---

## PART 4 — Cointegration & VECM

**Conceptual bridge from VAR (your exam 4a):** if series are individually $I(1)$ but a linear combination of them is stationary (cointegrated), modeling only $\Delta y_t$ throws away that long-run equilibrium information. If **not** cointegrated, differencing is fine — the answer is genuinely "it depends," and you must say what it depends on.

**Step 1 — VECM form and parameter meaning (review: formula required; your exam 4c, 5/5 — keep doing this):**
$$\Delta y_t = \Pi y_{t-1} + \Gamma\Delta y_{t-1} + u_t, \qquad \Pi = \alpha\beta'$$
- $\beta$ (cointegrating matrix): the stationary linear combinations — the long-run equilibrium relationships.
- $\alpha$ (loading/speed-of-adjustment matrix): how strongly each variable corrects back toward equilibrium after a deviation.
- $r = \text{rank}(\Pi)$: the cointegration rank, $0\le r\le K$. $r=0$: no cointegration (VAR in differences is right). $r=K$: all variables stationary already (VAR in levels is right). $0<r<K$: genuine VECM territory.

**Step 2 — VAR ↔ VECM transform (formula required):** VECM is just a reparametrization of VAR($p$) in levels — subtract $y_{t-1}$ from both sides and regroup lag coefficients; this is purely algebraic, not a different model.

**Step 3 — estimation: the Johansen approach (idea/intuition required, not full formula).**
Concentrated maximum likelihood → generalized eigenvalue problem on the residuals of $\Delta y_t$ and $y_{t-1}$ regressed on $\Delta y_{t-1},\dots$. Produces eigenvalues $\lambda_1>\dots>\lambda_K$ used both for estimating $\beta$ and for the rank test below.

**Step 4 — asymptotics with/without identification restrictions (your exam 4d, 0/5 — high-value gap):**
- Without restrictions: only $\Pi=\alpha\beta'$ is identified (not $\alpha,\beta$ separately — infinitely many observationally equivalent decompositions), and $\sqrt T(\hat\Pi-\Pi)$ is standard.
- With identifying restrictions imposed (e.g. normalization $\beta'=[I_r,\beta_1']$): $T(\hat\beta-\beta)$ has a **non-standard** (super-consistent) asymptotic distribution — converges faster than $\sqrt T$ because cointegrating relationships are "more identified" by the data than stationary regressions. $\sqrt T(\hat\alpha-\alpha)$ has a **standard** normal limiting distribution — ordinary inference applies to $\alpha$.
- **Memorize this contrast — it's a distinct, separately-gradable fact:** $\beta$ = superconsistent/non-standard; $\alpha$ = standard $\sqrt T$-asymptotically normal. This asymmetry is exactly why $\beta$ needs normalization to even talk about its distribution, while $\alpha$ doesn't.

**Step 5 — why normalization is needed:** because $\Pi=\alpha\beta'=(\alpha M)(M^{-1}\beta')$ for any invertible $M$ — $\alpha,\beta$ are only identified up to such a rotation. Standard normalization: $\beta'=[I_r,\beta_1']$.

**Step 6 — deterministic terms (formula required — commonly under-prepared):**
- Constant-mean-only $\mu_t=\mu_0$: can be fully **absorbed into the cointegrating relation** (rewrite as $\alpha(\beta', -\beta'\mu_0)[y_{t-1}',1]'$) — no separate intercept needed in the VECM.
- Linear trend $\mu_t=\mu_0+\mu_1t$: the trend term $\mu_1t$ can *also* be absorbed into cointegration, but this leaves behind a free general intercept $[-\alpha\beta'\mu_0+(I-\Gamma_1)\mu_1]$ that can take any value — i.e., you still need a free intercept term in the VECM even after absorbing the trend.
- **This matters concretely because the asymptotic distribution of the trace test depends on which deterministic terms are included** — always match your critical values table to the deterministic specification (constant only vs. constant+trend vs. + seasonal dummies).

**Step 7 — lag order selection in cointegrated VAR:** same IC logic as Part 3 (AIC/FPE vs BIC/HQ tradeoff), applied to the VAR-in-levels form before switching to VECM.

**Step 8 — trace test for rank (idea + formula required; ties directly to your exam context on the eigenvalues from Step 3):**
$$\text{Trace}(K,r_0) = -T\sum_{i=r_0+1}^K \ln(1-\lambda_i)$$
**Intuition:** if there are truly $r_0$ cointegrating relations, eigenvalues $\lambda_1,\dots,\lambda_{r_0}$ should be large (genuine stationary combinations) and $\lambda_{r_0+1},\dots,\lambda_K \approx 0$. The trace statistic sums up "how much cointegration is being left on the table" if you stop at $r_0$ — large leftover eigenvalues inflate the statistic, signaling you've undercounted $r$.
**Sequential testing procedure:** test $H_0: r=0$ vs $H_1: r>0$. If rejected, test $H_0: r=1$, … continue until you fail to reject at some $r^*$ → conclude $r=r^*$ cointegrating relations.

---

## PART 5 — Duration models (your strongest topic — keep it that way, don't over-study)

**Core relation to know cold:**
$$h(t) = \frac{f(t)}{S(t)} = -\frac{d\ln S(t)}{dt} \quad\Longleftrightarrow\quad S(t) = \exp(-H(t)), \quad H(t)=\int_0^t h(s)\,ds$$

**Why $h(t)$ is not a probability:** it's an instantaneous *rate* (units: 1/time), conditional on survival to $t$ — it can exceed 1 without contradiction, unlike $f(t)$ or $S(t)$.

**Why a flexible functional form is fine:** any positive $h(t)$ defines a valid survival process via $S(t)=\exp(-\int_0^t h(s)ds)$ — there's no "incorrectness" in positing Weibull/Gompertz/exponential; the specific failure mechanism is absorbed into parameters and residual variation rather than needing to be theoretically derived up front. Weibull: $h(t)=p\lambda(\lambda t)^{p-1}$ — $p>1$ increasing hazard, $p<1$ decreasing, $p=1$ constant (exponential).

**Proportional Hazards Model:** $h(t\mid x) = h_0(t)\exp(\beta'x)$.
- Exponential link is not arbitrary: preserves positivity (additive form could go negative), preserves proportional-rate interpretation (hazard scaled, not shifted), and makes Cox's **partial likelihood** tractable — you can estimate $\beta$ by conditioning on the *ranking* of failure times within each risk set, without ever specifying $h_0(t)$ parametrically. This is why Cox PHM is "semiparametric."
- Interpretation: $\exp(\hat\beta_j)$ = multiplicative effect on the hazard per unit increase in $x_j$.

**Specification checking — the logic, in order (this is the part you asked me to build intuition on):**
1. **Functional form check (CLL/log-cumulative-hazard plot):** plot $\ln H(t)$ vs $\ln t$. Weibull ⇒ straight line with slope $p$; exponential ⇒ slope exactly 1. Do this *first* — no point fitting covariates on top of a broken baseline.
2. **Proportionality check:** plot $\ln(-\ln \hat S(t\mid x))$ for different covariate groups. Parallel curves ⇒ proportional-hazards assumption holds (constant vertical distance = $\beta'(x_1-x_2)$, independent of $t$). Crossing/diverging curves ⇒ time-varying effect, PHM violated.
3. **Residual diagnostics** (Martingale/Schoenfeld residuals): check for systematic patterns once the model is fitted.
The ordering is diagnostic triage: rule out the biggest structural problem (wrong functional form) before trusting a subtler assumption (constant covariate effects) before trusting fine-grained residual patterns.

---

## PART 6 — Cross-cutting exam strategy

**How to read a question and route it (do this consciously in the first 30 seconds):**

1. **Multiple equations, no equation appears as a regressor in another** → SUR territory. Ask: exogenous or endogenous regressors? → determines SOLS/SGLS validity (Part 1).
2. **Multiple equations where the dependent variable of one appears as regressor in another** → SEM. Immediately ask: is identification given/assumed, or do I need to check it (order+rank), or do I need to estimate (2SLS/3SLS)? (Part 2)
3. **Single vector series over time, question mentions lags, stationarity, forecasting, Granger, IRF** → VAR (Part 3). Check "are variables $I(1)$/nonstationary and does the question mention cointegration/long-run/VECM" → if yes, Part 4 instead.
4. **Time-to-event / duration / hazard / censoring language** → Part 5, and relax — this is your strongest area.

**Efficiency-vs-consistency reflex:** whenever a question asks "is estimator X consistent" answer via the *moment condition* only. Whenever it asks "is X more efficient than Y" you must invoke the *extra homoskedasticity/covariance-shape condition* — never conflate the two, and always state which specific condition is doing the work (this exact conflation is what cost you the middle of Q1b).

**Rank-condition drill (your single biggest point-loss area):** for every SEM identification question, physically write out the full $B$ matrix (including zero entries from excluded variables), extract $R_gB$, and compute its rank by hand — don't just cite the order condition and stop.

**The "state every sub-step" discipline for test-statistic questions:** estimator formula → variance formula (with residual definition spelled out) → test statistic → asymptotic distribution under $H_0$ → explicit critical value / rejection rule. Each of these is graded as a separate line item — this is why your Q1c scored only 7/15 despite "knowing" the answer conceptually.

**Deterministic-terms and identification asymmetry (VECM) are commonly under-revised** — Part 4, Steps 4 and 6, deserve dedicated flashcards since they were 0/5 and count for real points.

---

## Formula sheet (memorize these verbatim)

**SUR**
$$\hat\beta_{SOLS} = \Big(\textstyle\sum X_i'X_i\Big)^{-1}\Big(\textstyle\sum X_i'y_i\Big), \quad \hat V_{SOLS} = \Big(\textstyle\sum X_i'X_i\Big)^{-1}\Big(\textstyle\sum X_i'\hat u_i\hat u_i'X_i\Big)\Big(\textstyle\sum X_i'X_i\Big)^{-1}$$
Consistency: $E(x_i'u_i)=0$, $E(x_i'x_i)$ nonsingular. Efficiency (FGLS): additionally $E(u_iu_i'\mid x_i)=\Omega$.

**t-test / Wald**
$$t=\frac{\hat\beta_j - c}{se(\hat\beta_j)}\to_d N(0,1), \quad \text{reject if } |t|>\Phi^{-1}(1-\alpha/2)$$
$$W=(R\hat\theta-r)'[R\hat VR']^{-1}(R\hat\theta-r)\to_d \chi^2_J$$

**SEM identification**
Order (necessary): $J_g \ge G-1$. Rank (necessary & sufficient): $\text{rank}(R_gB)=G-1$.

**3SLS as GMM**: $W=(N^{-1}\sum Z_i'\hat\Omega Z_i)^{-1}$; optimal GMM: $W=(N^{-1}\sum Z_i'\hat u_i\hat u_i'Z_i)^{-1}$.

**VAR stationarity**: roots of $\det(I-A_1z-\dots-A_pz^p)=0$ must satisfy $|z|>1$.

**Granger causality Wald**: $H_0: R\,\text{vec}(B)=0$ (relevant off-diagonal lag coefficients = 0); $\tilde F = W/J \sim F(J,T-Kp-1)$.

**Cholesky IRF**: $\Sigma_u = PP'$, $P$ lower triangular; impact response to unit shock $j$ = column $j$ of $P$.

**VECM**: $\Delta y_t = \alpha\beta' y_{t-1} + \Gamma\Delta y_{t-1} + u_t$.

**Trace test**: $\text{Trace}(K,r_0) = -T\sum_{i=r_0+1}^K \ln(1-\lambda_i)$.

**Duration**: $h(t)=f(t)/S(t) = -d\ln S(t)/dt$; $S(t)=\exp(-H(t))$; PHM: $h(t\mid x)=h_0(t)\exp(\beta'x)$.

---

*Suggestion: turn Parts 1–2 and Part 4 Steps 4/6 into active-recall flashcards first — these map directly onto your lowest-scoring exam questions (2b: 0/12, 4d: 0/5, 3e: 0/6, 1c: 7/15).*

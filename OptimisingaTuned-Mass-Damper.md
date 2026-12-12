# Optimising a tuned-mass damper for a pedestrian bridge

[Course home](README.md) · [Run in Colab](https://colab.research.google.com/github/ph7klw76/computational_thinking_in_physics/blob/main/tmd/bridge.ipynb) · [Teaching slides](tmd/bridge-slides.pdf) · [Worked solution](tmd/README.md) · [Python source](tmd/bridge.py)

## Can an extra mass make a bridge move less?

Imagine a crowd walking in step. Each step gives the deck a small vertical push. If the pushes arrive at the right point in each cycle, they can build up a large oscillation. An engineer proposes hanging a 1,000 kg mass beneath a bridge whose first vertical mode has a modal mass of 20,000 kg.

**Predict before you play.** At the bridge's original resonance, which will move farther, the deck or the suspended mass? Will the attachment help at *every* walking frequency?

![Slow-motion comparison of the bare deck and a deck with a suspended mass. Both respond to a 2 Hz vertical force. The suspended mass moves farther than the fitted deck.](tmd/motion.gif)

The two decks share a displacement scale. The animation stretches one steady cycle from 0.5 s to 3 s. The spring symbol represents the spring and dashpot together. In the [interactive notebook](tmd/bridge.ipynb), change the drive from 2.000 to 1.795 Hz. Compare **both decks at the same frequency**.

The spring transfers energy between the deck and absorber. The dashpot dissipates energy when they move at different velocities. If the two velocities coincide, the dashpot dissipates no power at that instant. The power loss is $c_t(\dot y_2-\dot y_1)^2$.

[Example of an installed damper](https://github.com/user-attachments/assets/aa4f75b9-a018-4e49-bcaf-525128290555) · [Tuned-mass damper video](https://www.youtube.com/watch?v=vLaFAKnaRJU) · [Millennium Bridge footage](https://www.youtube.com/watch?v=g37pKBl3DfE)

The Millennium Bridge footage illustrates lateral motion. This exercise models a prescribed **vertical** load. The parameters are teaching inputs. A real serviceability assessment also needs a site-specific loading model, other modes, travel limits and an appropriate comfort criterion.

## 1. Define the model

Take downward displacements from static equilibrium as positive. Both $y_1$ (deck) and $y_2$ (absorber) are measured in metres relative to the ground. The absorber stroke is the relative displacement $y_2-y_1$. Assume linear springs, viscous damping, a stationary support, small motion and one retained bridge mode. Gravity is balanced at equilibrium.

| Quantity | Symbol | Assigned value |
|---|---|---|
| Deck modal mass | $M$ | 20,000 kg |
| Deck natural frequency | $f_n$ | 2.0 Hz |
| Deck damping ratio | $\zeta_M$ | 0.02 |
| Peak modal force | $F_0$ | 30,000 N |
| Mass ratio | $r=m/M$ | 0 to 0.10 in steps of 0.01 |
| Tuning ratio | $q=f_t/f_n$ | 1.00 |
| Absorber damping ratio | $\zeta_t$ | 0.10 |

Convert hertz to radians per second before computing spring stiffnesses (N/m) and damping coefficients (N·s/m).

$$
\omega_0=2\pi f_n,\qquad k=M\omega_0^2,\qquad c=2\zeta_M M\omega_0
$$

$$
m=rM,\qquad \omega_t=q\omega_0,\qquad k_t=m\omega_t^2,\qquad c_t=2\zeta_t m\omega_t
$$

The forcing is $F(t)=F_0\cos(\Omega t)$ with $\Omega=2\pi f$. Only the deck is driven.

## 2. Draw the forces

Compare the original diagrams for the [bare bridge](https://github.com/user-attachments/assets/d0d85ba0-6094-406b-ad8d-d66e2787ce3a) and the [coupled system](https://github.com/user-attachments/assets/a05b043a-c869-40ca-a44b-969a3b2f1006). In this exercise the deck mass is always uppercase M and the suspended mass is lowercase m.

Without the attachment, the deck obeys

$$
M\ddot y_1+c\dot y_1+ky_1=F(t).
$$

With the attachment, the same spring and dashpot act on the two masses in opposite directions.

$$
M\ddot y_1+c\dot y_1+ky_1+c_t(\dot y_1-\dot y_2)+k_t(y_1-y_2)=F(t)
$$

$$
m\ddot y_2+c_t(\dot y_2-\dot y_1)+k_t(y_2-y_1)=0.
$$

**Check the signs.** Add the two equations. All internal forces should cancel. Why would attaching the absorber dashpot directly to the ground change this test?

For $r>0$, write $\mathbf y=(y_1,y_2)^T$ and collect the coefficients.

$$
\mathbf M=\begin{bmatrix}M&0\\0&m\end{bmatrix},\qquad
\mathbf C=\begin{bmatrix}c+c_t&-c_t\\-c_t&c_t\end{bmatrix},\qquad
\mathbf K=\begin{bmatrix}k+k_t&-k_t\\-k_t&k_t\end{bmatrix}
$$

$$
\mathbf M\ddot{\mathbf y}+\mathbf C\dot{\mathbf y}+\mathbf K\mathbf y
=\begin{bmatrix}F(t)\\0\end{bmatrix}.
$$

At $r=0$, use the bare deck equation. Keeping an empty second coordinate would make the mass matrix singular.

## 3. Complete the three investigations

### A. How does added mass split the modes?

Set damping and forcing to zero. Substitute $\mathbf y=\mathbf v e^{i\omega t}$ to obtain the generalised eigenproblem

$$
\mathbf K\mathbf v=\omega^2\mathbf M\mathbf v.
$$

Report the bare frequency separately, then print ten rows for 1% through 10% added mass. Give the higher and lower frequencies in Hz. Plot both branches. Which mode has opposite signs in its two eigenvector components?

### B. Where is the largest forced displacement?

Use the 5% design with its prescribed damping. Solve for the complex steady displacement **per newton** at each of 601 frequencies from 0.500 through 3.500 Hz, including both endpoints, in steps of 0.005 Hz.

$$
(\mathbf K+i\Omega\mathbf C-\Omega^2\mathbf M)
\begin{bmatrix}H_1\\H_2\end{bmatrix}
=\begin{bmatrix}1\\0\end{bmatrix}.
$$

Report the sampled peak frequency and $|H_1|$ in m/N. Multiply by $F_0$ to obtain the displacement amplitude in metres. Explain why an undamped eigenfrequency and a damped response maximum can differ.

### C. Does the time simulation agree?

Keep the same 5% design. Set $f=f_n=2$ Hz and start both masses from rest at equilibrium. Integrate from 0 to 60 s. Calculate deck acceleration from the force balance and evaluate its root mean square over the final 20 s.

$$
a_{\mathrm{RMS}}=\sqrt{\frac{1}{20}\int_{40}^{60}\ddot y_1(t)^2\,dt}.
$$

The interval contains 40 complete cycles. Compare with the steady harmonic prediction $\Omega^2 F_0|H_1|/\sqrt{2}$ **at 2 Hz**. Why would using the peak from part B give a different answer?

## 4. Choose a design objective

Keep $r=0.05$. Vary $q$ from 0.85 to 1.10 and $\zeta_t$ from 0.01 to 0.30. Minimise the largest sampled $|H_1|$ across the band in part B. Recheck the candidate with a 0.0005 Hz grid.

For comparison, the classical Den Hartog starting values for force excitation and an **undamped** primary oscillator are

$$
q_{\mathrm{DH}}=\frac{1}{1+r},\qquad
\zeta_{t,\mathrm{DH}}=\sqrt{\frac{3r}{8(1+r)}}.
$$

The deck in this exercise has 2% damping. Use its actual response to evaluate the design. [Reference on classical tuning conventions, Table 3.3](https://aisberg.unibg.it/retrieve/e40f7b8b-9b9e-afca-e053-6605fe0aeaf2/DT_Salvi_Jonathan_2014.pdf#page=48)

**Submit** your mode table, response plot, RMS calculation and a short recommendation. Would you choose the same design for a crowd that always walks at 2 Hz and a crowd with variable cadence? Consider a maximum one-sided absorber travel of 150 mm. Report what your model can establish and what you would need to measure.

[Check your reasoning and numerical answers](tmd/README.md)

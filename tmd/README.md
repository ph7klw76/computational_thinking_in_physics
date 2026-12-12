# Worked solution · Tuned-mass damper

[Problem](../OptimisingaTuned-Mass-Damper.md) · [Open in Colab](https://colab.research.google.com/github/ph7klw76/computational_thinking_in_physics/blob/main/tmd/bridge.ipynb) · [Python model](bridge.py) · [Slides](bridge-slides.pdf)

## Run the calculation

From the repository root, run these commands in a Python environment with NumPy, SciPy and Matplotlib.

~~~sh
python -m pip install numpy scipy matplotlib
python tmd/bridge.py
python tmd/test_bridge.py
python tmd/figures.py
~~~

The first script prints the three assigned results and the design extension. The second checks the model, and the third recreates the plots and animation. The [notebook](bridge.ipynb) embeds the calculations so it can run without a checkout. Change the four parameters in its first experiment cell and run that cell again. To refresh the embedded code after editing the Python files, install `nbformat` and run `python tmd/make_notebook.py`.

## 1. Free vibration

At 5% added mass, $m=1000$ kg. The deck has $k=3\,158\,273.41$ N/m and $c=10\,053.10$ N·s/m. The attachment has $k_t=157\,913.67$ N/m and $c_t=2513.27$ N·s/m.

For exact tuning let $\lambda=(f/f_n)^2$. Dividing the characteristic determinant by $Mm\omega_0^4$ gives

$$
\lambda^2-(2+r)\lambda+1=0,\qquad
f_{\pm}=f_n\sqrt{\frac{2+r\pm\sqrt{r^2+4r}}{2}}.
$$

The product $f_- f_+=f_n^2=4$ Hz² is a useful independent check. The second row gives $v_2/v_1=1/(1-\lambda)$. The masses move together in the low mode and oppositely in the high mode.

The bare bridge has **one mode at 2.000000 Hz**.

| Added mass | Higher (Hz) | Lower (Hz) |
|---:|---:|---:|
| 1% | 2.102498 | 1.902498 |
| 2% | 2.146415 | 1.863572 |
| 3% | 2.180691 | 1.834281 |
| 4% | 2.209975 | 1.809975 |
| **5%** | **2.236068** | **1.788854** |
| 6% | 2.259893 | 1.769995 |
| 7% | 2.281999 | 1.752849 |
| 8% | 2.302744 | 1.737058 |
| 9% | 2.322375 | 1.722375 |
| 10% | 2.341073 | 1.708618 |

![The two mode frequencies separate as the mass ratio increases. Only one point appears at zero added mass.](modes.png)

## 2. Harmonic response

Solve the complex linear system at each grid point. For an independent check, define $B=k_t+i\Omega c_t$ and $D=k-M\Omega^2+i\Omega c$. Eliminating $H_2$ gives

$$
H_1=\frac{B-m\Omega^2}{(D+B)(B-m\Omega^2)-B^2}.
$$

The largest sampled magnitude for the assigned design is **2.34167396 × 10⁻⁶ m/N at 1.795 Hz**, or **70.25 mm** under the specified peak force. Damping and the frequency-dependent numerator shift the forced maximum away from the free-mode frequencies.

![Deck compliance versus forcing frequency. The bare peak is at 2 Hz. The assigned design has unequal peaks and the optimised design nearly balances them.](response.png)

At 2 Hz the attachment reduces the deck amplitude from 237.47 to 32.28 mm. At 1.795 Hz the bare deck moves 48.03 mm and the fitted deck moves 70.25 mm. A smaller worst peak across a band can coexist with larger motion at particular frequencies.

## 3. Time-domain check

The state consists of both displacements followed by both velocities. Start with four zeros. At each step solve the acceleration from the net force on each mass. At time zero the deck acceleration must equal $F_0/M=1.5$ m/s².

An adaptive DOP853 integration sampled at 200 Hz gives **3.604270 m/s² RMS** over 40–60 s. Doubling the sample rate preserves the displayed result. Independently, a sinusoidal displacement of amplitude 0.03227844 m at 2 Hz gives

$$
a_{\mathrm{RMS}}=\frac{(4\pi)^2(0.03227844)}{\sqrt{2}}
\approx 3.60427\ \mathrm{m/s^2}.
$$

![Acceleration starting from rest, the highlighted 40–60 second interval, and two settled cycles in the last second.](acceleration.png)

The bare bridge gives 26.5163 m/s² over the same interval. The reduction is about 86.4%. These are linear model predictions for the assigned load. The large bare displacement warrants checking the small-motion assumption.

## 4. Optimisation and transfer

At fixed 5% mass, the seeded differential-evolution search minimises the maximum sampled displacement per newton. The classical starting values are $q=0.95238$ and $\zeta_t=0.13363$. The bounded numerical search accounts for the bridge damping.

| Quantity | Assigned | Numerical candidate |
|---|---:|---:|
| Frequency ratio | 1.00000 | 0.94612 |
| Absorber damping ratio | 0.10000 | 0.13636 |
| Peak compliance on the assigned grid (µm/N) | 2.34167 | 1.66769 |
| Deck RMS at 2 Hz (m/s²) | 3.604 | 5.123 |
| Largest one-sided relative travel on the grid (mm) | 223.2 | 166.7 |

The candidate lowers the sampled worst peak by about **28.8%**. The finer grid gives about 1.66782 µm/N for the candidate. This is a numerical comparison within the stated bounds.

For a known 2 Hz load, the assigned design gives lower acceleration. For uncertain cadence and a displacement objective, the candidate has a smaller worst peak. **Neither meets a 150 mm travel limit across the full band.** Add the constraint $F_0\max_f|H_2-H_1|\leq0.150$ m and repeat the search. Subtract the complex responses before taking the magnitude to retain their relative phase.

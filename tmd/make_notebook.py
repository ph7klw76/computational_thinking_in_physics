"""Build a standalone notebook with the same calculations as the CLI."""
from pathlib import Path
import nbformat as nb

root = Path(__file__).resolve().parent
md, code = nb.v4.new_markdown_cell, nb.v4.new_code_cell
model = (root/"bridge.py").read_text(encoding="utf8").split('if __name__')[0].strip()
figures = (root/"figures.py").read_text(encoding="utf8").split('if __name__')[0]
figures = figures.replace("HERE = Path(__file__).resolve().parent", "")
figures = "\n".join(line for line in figures.splitlines() if not line.startswith("from bridge import"))
cells = [
    md("""# Can a small mass quiet a bridge?
A 20,000 kg vertical mode is driven by a 30 kN harmonic force at 2 Hz. A 1,000 kg mass hangs beneath it. **Predict** which moves farther, the deck or the attached mass. What changes when the crowd walks more slowly?

Run all cells in order. In Colab, use **Runtime → Run all**. Change the experiment controls and rerun that cell to compare cases. The embedded model uses NumPy, SciPy and Matplotlib. The data are synthetic. Save your own copy to keep edits."""),
    code(model,metadata={"cellView":"form"}),
    code("%matplotlib inline\nfrom IPython.display import HTML, display\n"+figures,metadata={"cellView":"form"}),
    md("""## 1 · Observe a cycle
Both decks use the same displacement scale. Positive means downward. The animated spring symbol represents the spring and dashpot together. Each three-second loop shows one steady cycle. The bridge and mass can move in different directions during part of a cycle. Relative velocity allows the dashpot to dissipate energy."""),
    code("""#@title Change the drive and the absorber, then run this cell
drive_hz = 2.0 #@param {type:"slider", min:0.5, max:3.5, step:0.005}
mass_percent = 5 #@param {type:"slider", min:1, max:10, step:1}
tuning_ratio = 1.0 #@param {type:"slider", min:0.85, max:1.1, step:0.005}
loss_ratio = 0.10 #@param {type:"slider", min:0.01, max:0.30, step:0.01}
design = (mass_percent/100, tuning_ratio, loss_ratio)
bare = FORCE * response(drive_hz,0)[0]
deck, mass = FORCE * response(drive_hz,*design)
print(f'Bare deck {abs(bare)*1000:.2f} mm | fitted deck {abs(deck)*1000:.2f} mm | relative stroke amplitude {abs(mass-deck)*1000:.2f} mm')
movie = motion(design[0],drive_hz,*design[1:])
display(HTML(movie.to_jshtml()))
plt.close('all')"""),
    md("""Try 1.795 Hz with the original 5% design. Can the attachment increase motion at that frequency? Compare the two deck amplitudes. The following assignment cells always use the specified baseline."""),
    md(r"""## 2 · Find the two modes
Solve $K v = \omega^2 M v$ without damping or forcing. At zero mass the absorber coordinate disappears. Predict what happens to the gap between modes as the attached mass grows."""),
    code("""print('Bare bridge:', modes(0), 'Hz')
print('Mass (%)   High (Hz)   Low (Hz)')
for percent in range(1,11):
    low, high = modes(percent/100)
    print(f'{percent:8} {high:11.6f} {low:10.6f}')
    assert np.isclose(low*high, FREQUENCY**2)
mode_plot()
plt.show()"""),
    md(r"""## 3 · Sweep the forcing frequency
Solve $(K+i\Omega C-\Omega^2M)H=(1,0)^T$. The deck component is in m/N. At fixed 5% mass, compare exact tuning with the design that minimises the largest sampled displacement per unit force. Check the result on a grid ten times finer."""),
    code("""q, z = optimise()
fine = np.linspace(.5,3.5,6001)
for args in [(0,), (.05,), (.05,q,z)]:
    f,h = peak(*args)
    print(f'Peak {h:.8e} m/N at {f:.3f} Hz | finer peak {peak(*args,grid=fine)[1]:.8e} m/N')
print(f'Selected tuning {q:.5f}, damping {z:.5f}')
sweep_plot(q,z)
plt.show()"""),
    md(r"""## 4 · Check the acceleration
Integrate from rest for 60 s. Calculate the RMS over 40–60 s and compare with $\Omega^2 F_0 |H_1|/\sqrt{2}$ for a settled sinusoid. What would change if you included the start-up transient?"""),
    code("""t, a, rms = simulate()
steady = OMEGA**2*FORCE*abs(response(2)[0])/np.sqrt(2)
assert np.isclose(rms,steady,rtol=1e-6)
print(f'Time integration {rms:.6f} m/s² | phasor {steady:.6f} m/s²')
record_plot()
plt.show()"""),
    md("""## 5 · Defend a design
A second bridge has a limit on the relative travel of its absorber. Compare both designs at 2 Hz and across the full frequency range. Which would you investigate further if relative travel must stay below 150 mm from equilibrium? If both fail, propose a new constraint for the search. Identify two omitted effects that would matter on a real bridge."""),
    code("""for args in [(.05,1,.1), (.05,q,z)]:
    H = response(GRID,*args)
    travel = FORCE*abs(H[:,1]-H[:,0])
    accel = OMEGA**2*FORCE*abs(response(2,*args)[0])/np.sqrt(2)
    print(f'Tuning {args[1]:.4f} | 2 Hz RMS {accel:.3f} m/s² | largest stroke amplitude {travel.max()*1000:.1f} mm')""")
]
for i, cell in enumerate(cells):
    cell.id = f"bridge-{i}"
book = nb.v4.new_notebook(cells=cells, metadata={"kernelspec":{"name":"python3","display_name":"Python 3","language":"python"}})
nb.write(book,root/"bridge.ipynb")

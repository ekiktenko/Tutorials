# Tutorials on various topics of physics and math

Explore finite spaces and surfaces, then simulate spin chains, quantum circuits and noisy qubits. The notebooks include saved plots and numerical results.

## Running the tutorials

The [manifolds simulator](./topology/manifolds_simulator.html) runs offline in a browser. For the notebooks, use Python 3.12. From the repository root on macOS or Linux, run

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m jupyterlab
```

Open a notebook and run its cells in order. Keep the Ising notebook alongside `qutils.py`. The scrambling tutorial uses Qiskit Aer and simulates up to 20 qubits, so a full run can take several minutes.

## Tutorials

### Topology

- [Finite topologies](./topology/Finite_topologies.ipynb) enumerates all topologies on one to four labeled points and tests separation axioms $T_0$ through $T_4$.
- [Examples in topology](./topology/Examples_in_Topology.ipynb) explores continuity, open maps and quotient spaces through four counterexamples.
- [Manifolds simulator](./topology/manifolds_simulator.html) asks whether an ant can distinguish a flat torus from a Klein bottle. Guide the ant with WASD, leave a trail, and plant a flag to see what happens when you return to your starting point. Explore seven surfaces or try to identify a mystery surface in quiz mode. Download the file and open it in your browser (English and Russian).

### Quantum physics

- [Band spectra](./quantum_physics/Band_spectra.ipynb) compares the square-lattice dispersion with the two bands near a Dirac point in graphene.
- [Transverse-field Ising model](./quantum_physics/Transverse_field_Ising_and_Jordan-Wigner_transform.ipynb) explores the phase transition using the Jordan-Wigner transformation.
- [Quantum information scrambling](./quantum_physics/Quantum_information_scrambling.ipynb) tracks mutual information under Haar-random evolution, simulates many-body teleportation and compares two-point correlations with out-of-time-order correlators.
- [Zero-noise extrapolation](./quantum_physics/Zero_noise_extrapolation.ipynb) uses time stretching to estimate a noise-free qubit observable and compares the bias and variance of polynomial fits at a fixed measurement budget.
- [`qutils.py`](./quantum_physics/qutils.py) provides helper functions for quantum states, entropy, and mutual information.

## Checks and license

Run `python -m unittest discover -s tests` from the repository root to check the quantum utilities.

Released under the [MIT license](./LICENSE).

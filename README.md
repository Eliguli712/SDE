# SDE
Stochastic Differential Equations

## Contents

- [`qfi-concurrent-noise/`](qfi-concurrent-noise/): *Concurrent noise can strictly increase the quantum Fisher information of a fixed sensing protocol* — paper (PDF, LaTeX), Lean 4 proof, numerical verification

## How `qfi-concurrent-noise` relates to SDEs, statistical inference and maximum entropy

The paper studies a three-level system with Hamiltonian $`H=\theta G`$ and one jump operator
$`L=\sqrt{\Gamma}\,|+\rangle\langle g|`$, started in $`|g\rangle`$, and proves that the quantum Fisher information
(QFI) about $`\theta`$ is strictly larger with the noise ($`\Gamma>0`$) than without it. Each connection below is
stated for that model. Every model-specific statement is checked numerically by
[`qfi-concurrent-noise/sde_connections.py`](qfi-concurrent-noise/sde_connections.py) (18 checks, output in
[`sde_connections_output.txt`](qfi-concurrent-noise/sde_connections_output.txt)); the tags S1–S7 point to its lines.

### 1. The master equation is the average of a stochastic differential equation

The paper's dynamics is a Lindblad master equation [3, 4]. It describes the *average* state. The same dynamics can
be unravelled into a stochastic Schrödinger equation for a pure state $`\psi_t`$ whose average
$`\mathbb{E}\,|\psi_t\rangle\langle\psi_t|`$ solves the master equation:

- **Quantum jumps** (an SDE driven by a Poisson process) [5]: between jumps $`\psi`$ evolves under
  $`H-\tfrac{i}{2}L^\dagger L`$ and is renormalised; a jump $`\psi\to L\psi/\lVert L\psi\rVert`$ happens at rate
  $`\langle L^\dagger L\rangle`$.
- **Quantum state diffusion** (an Itô SDE driven by a complex Wiener process $`\xi`$) [6]:

```math
d\psi=\Big[-iH-\tfrac12\big(L^\dagger L-2\langle L^\dagger\rangle L+\langle L^\dagger\rangle\langle L\rangle\big)\Big]\psi\,dt
+\big(L-\langle L\rangle\big)\psi\,d\xi,\qquad \mathbb{E}\,|d\xi|^2=dt,\quad d\xi^2=0 .
```

In this model the jump picture is explicit. The state stays $`|g\rangle`$ until a single jump at an exponentially
distributed time $`s`$ (rate $`\Gamma`$), becomes $`|+\rangle`$, and then accumulates the phase for the remaining time
$`t-s`$. After the jump $`L\psi=0`$, so there is never a second one. Averaging over $`s`$ gives exactly the paper's
Lemma 1:

```math
\rho(t)=e^{-\Gamma t}|g\rangle\langle g|+\int_0^t\Gamma e^{-\Gamma s}\,|\psi_{t-s}\rangle\langle\psi_{t-s}|\,ds,
\qquad |\psi_u\rangle=e^{-i\theta G u}|+\rangle .
```

S1–S3: both SDEs, integrated numerically with generic schemes, reproduce the master-equation state; no simulated
trajectory jumps twice; the average over $`s`$ matches the master equation to $`2\times10^{-16}`$.

Behind both unravellings is a unitary evolution of system plus environment that solves a quantum stochastic
differential equation in the sense of Hudson and Parthasarathy [7]. The proof of the paper's Proposition 1 uses its
discrete-time version: a Trotter product of the parameter step with a collision (Stinespring) step.

### 2. Statistical inference: what the system and the environment know about θ

$`F_Q`$ is the Fisher information of the best measurement on the system alone; with $`\nu`$ repetitions it sets the
quantum Cramér–Rao bound $`\mathrm{Var}\,\hat\theta\ge 1/(\nu F_Q)`$ [1]. The emitted quanta carry information too:
Gammelmark and Mølmer derived the Fisher information and the Cramér–Rao limit for continuous measurements on an
open quantum system [8]. In this model the record is a single emission time $`s`$. Its distribution does not depend
on $`\theta`$, but given $`s`$ the system is in the pure state $`|\psi_{t-s}\rangle`$, whose QFI is $`(t-s)^2`$.
Recording $`s`$ and then measuring the system optimally gives

```math
F_{\mathrm{rec}}(\Gamma)=\int_0^t\Gamma e^{-\Gamma s}(t-s)^2\,ds
=t^2-\frac{2t}{\Gamma}+\frac{2\,(1-e^{-\Gamma t})}{\Gamma^2},
\qquad F_Q(\Gamma)\le F_{\mathrm{rec}}(\Gamma)\le t^2 .
```

S4: $`F_{\mathrm{rec}}`$ equals the QFI of the joint state of system and environment (computed from the collision-model
dilation as its time step goes to 0) and, unlike $`F_Q`$, does not depend on $`\theta`$. Discarding the environment is
what costs information; the paper's point is that even after discarding it, $`F_Q(\Gamma)>F_Q(0)=0`$.

The classical counterpart is inference for a diffusion $`dX_t=b_\theta(X_t)\,dt+\sigma\,dW_t`$ observed continuously:
Girsanov's theorem gives the likelihood ratio, and the Fisher information is
$`\mathbb{E}\int_0^T(\partial_\theta b_\theta(X_t))^2/\sigma^2\,dt`$ [9].

### 3. Maximum entropy: entropy is not information

Jaynes's maximum-entropy principle chooses the least committal distribution compatible with what is known [10];
with a uniform reference this is the same as minimising the relative entropy to it. Fisher information is the
curvature of the relative entropy: $`D(p_\theta\Vert p_{\theta+\delta})=\tfrac12F\delta^2+O(\delta^3)`$. For quantum
states the curvature of $`D(\rho\Vert\sigma)=\mathrm{Tr}\,\rho(\log\rho-\log\sigma)`$ is the Kubo–Mori metric
$`F_{\mathrm{KM}}`$, a different monotone metric from the SLD quantum Fisher information used in the paper. The SLD
metric is the smallest monotone metric [2], so $`F_{\mathrm{KM}}\ge F_Q`$; here the inequality is strict because
$`\rho`$ and $`\partial_\theta\rho`$ do not commute (S6: $`F_{\mathrm{KM}}/F_Q\ge1.0057`$ on the grid checked). The
Cramér–Rao bound that can be attained is the one with $`F_Q`$ [1].

The model also shows that more entropy does not mean less information about $`\theta`$. The von Neumann entropy of
$`\rho(t)`$ is 0 at $`\Gamma=0`$, positive for every $`\Gamma>0`$ (the state is mixed, since
$`0<e^{-\Gamma t}<1`$), and returns to 0 as $`\Gamma\to\infty`$ (the state approaches the pure state
$`|\psi_t\rangle`$), while $`F_Q`$ rises from 0 to $`t^2`$. For intermediate noise the state is both
more mixed and more informative (S5: for $`\theta t=0.5, 2, 5`$ the entropy peaks at 0.71, 0.84 and 1.07 nats,
at $`\Gamma t\approx0.63, 0.79, 1.0`$).

Finally, the classical link between entropy, Fisher information and the simplest SDE: if $`Y_v=X+\sqrt{v}\,Z`$ is
$`X`$ smoothed by Brownian motion, de Bruijn's identity $`\tfrac{d}{dv}H(Y_v)=\tfrac12J(Y_v)`$ ties the growth of
the entropy along the heat flow to the Fisher information $`J`$ [11] (S7).

Run the checks (about 20 s; Python 3 with NumPy and SciPy):

```sh
cd qfi-concurrent-noise && python3 sde_connections.py
```

### References

1. S. L. Braunstein and C. M. Caves, Statistical distance and the geometry of quantum states, *Phys. Rev. Lett.* **72**, 3439 (1994). https://doi.org/10.1103/PhysRevLett.72.3439
2. D. Petz, Monotone metrics on matrix spaces, *Linear Algebra Appl.* **244**, 81 (1996).
3. G. Lindblad, On the generators of quantum dynamical semigroups, *Commun. Math. Phys.* **48**, 119 (1976).
4. V. Gorini, A. Kossakowski and E. C. G. Sudarshan, Completely positive dynamical semigroups of N-level systems, *J. Math. Phys.* **17**, 821 (1976).
5. J. Dalibard, Y. Castin and K. Mølmer, Wave-function approach to dissipative processes in quantum optics, *Phys. Rev. Lett.* **68**, 580 (1992). https://doi.org/10.1103/PhysRevLett.68.580
6. N. Gisin and I. C. Percival, The quantum-state diffusion model applied to open systems, *J. Phys. A: Math. Gen.* **25**, 5677 (1992). https://doi.org/10.1088/0305-4470/25/21/023
7. R. L. Hudson and K. R. Parthasarathy, Quantum Ito's formula and stochastic evolutions, *Commun. Math. Phys.* **93**, 301–323 (1984). https://doi.org/10.1007/BF01258530
8. S. Gammelmark and K. Mølmer, Fisher information and the quantum Cramér–Rao sensitivity limit of continuous measurements, *Phys. Rev. Lett.* **112**, 170401 (2014). https://doi.org/10.1103/PhysRevLett.112.170401
9. Yu. A. Kutoyants, *Statistical Inference for Ergodic Diffusion Processes*, Springer, London (2004). https://doi.org/10.1007/978-1-4471-3866-2
10. E. T. Jaynes, Information theory and statistical mechanics, *Phys. Rev.* **106**, 620 (1957); II, *Phys. Rev.* **108**, 171 (1957).
11. A. J. Stam, Some inequalities satisfied by the quantities of information of Fisher and Shannon, *Information and Control* **2**, 101–112 (1959), eq. (2.12), which Stam credits to N. G. de Bruijn. https://doi.org/10.1016/S0019-9958(59)90348-1

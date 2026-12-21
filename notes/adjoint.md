# Eigenvalue Adjoint Sensitivity
We want to know how the resonance, $\lambda$, changes with respect to the permittivity distribution, $\epsilon$. i.e. we want $\frac{\partial\lambda}{\partial\epsilon}$.

Recall, that $\lambda = \frac{2\pi}{\mathrm{Re}(k_0)}$. Then,
$$\begin{equation}\begin{aligned}
\frac{\partial\lambda}{\partial\epsilon}=2\pi\frac{\partial}{\partial\epsilon}\mathrm{Re}(k_0)^{-1}&=-\frac{2\pi}{\mathrm{Re}(k_0)^2}\frac{\partial}{\partial\epsilon}\mathrm{Re}(k_0)\\
&=-\frac{2\pi}{\mathrm{Re}(k_0)^2}\mathrm{Re}\left(\frac{\partial k_0}{\partial\epsilon}\right)
\end{aligned}\end{equation}$$

We also want to know how the optical quality factor, $Q$, changes with respect to the permittivity distribution, $\epsilon$. i.e. we want $\frac{\partial Q}{\partial\epsilon}$.

Recall, that $Q = \frac{\mathrm{Re}(k_0)}{2|\mathrm{Im}(k_0)|}$. Then,
$$\begin{equation}\begin{aligned}
\frac{\partial Q}{\partial\epsilon}&=\frac{1}{2}\left[\frac{1}{|\mathrm{Im}(k_0)|}\frac{\partial}{\partial\epsilon}\mathrm{Re}(k_0)-\frac{\mathrm{Re}(k_0)}{\mathrm{Im}(k_0)^2}\left(\frac{\partial}{\partial\epsilon}\mathrm{Im}(k_0)\right)\frac{\partial}{\partial\mathrm{Im}(k_0)}|\mathrm{Im}(k_0)|\right]\\
&=\frac{1}{2}\left[\frac{1}{|\mathrm{Im}(k_0)|}\frac{\partial}{\partial\epsilon}\mathrm{Re}(k_0)-\frac{\mathrm{Re}(k_0)}{\mathrm{Im}(k_0)^2}\left(\frac{\partial}{\partial\epsilon}\mathrm{Im}(k_0)\right)\mathrm{sgn(\mathrm{Im}(k_0))}\right]\\
&=\frac{1}{2}\left[\frac{1}{|\mathrm{Im}(k_0)|}\mathrm{Re}\left(\frac{\partial k_0}{\partial\epsilon}\right)-\frac{\mathrm{Re}(k_0)}{\mathrm{Im}(k_0)^2}\mathrm{Im}\left(\frac{\partial k_0}{\partial\epsilon}\right)\mathrm{sgn(\mathrm{Im}(k_0))}\right]\\
\end{aligned}\end{equation}$$

Notice that both of them depend on $\frac{\partial k_0}{\partial\epsilon}$. 

We can derive that by recalling that $k_0 = \sqrt{k_0^2}$. Then, by letting $k_0=u^{1/2}$, we have:
$$\begin{equation}\begin{aligned}
\frac{\partial k_0}{\partial\epsilon} = \frac{\partial u^{1/2}}{\partial\epsilon} = \frac{u^{-1/2}}{2}\frac{\partial u}{\partial\epsilon}=\frac{1}{2\sqrt{u}}\frac{\partial u}{\partial\epsilon} = \frac{1}{2k_0}\frac{\partial k_0^2}{\partial\epsilon}
\end{aligned}\end{equation}$$

Thus, $\frac{\partial\lambda}{\partial\epsilon}$ and $\frac{\partial Q}{\partial\epsilon}$ depend on $\frac{\partial k_0}{\partial\epsilon}$, which depends on $\frac{\partial k_0^2}{\partial\epsilon}$.

To find $\frac{\partial k_0^2}{\partial\epsilon}$, recall the eigenfrequency formulation $\mathbf{A}\mathbf{e}=k_0^2\mathbf{e}$. Then,
$$\begin{equation}\begin{aligned}
\frac{\partial}{\partial\epsilon}(\mathbf{A}\mathbf{e}) &= \frac{\partial}{\partial\epsilon}(k_0^2\mathbf{e})\\
\left(\frac{\partial\mathbf{A}}{\partial\epsilon}\right)\mathbf{e}+\mathbf{A}\left(\frac{\partial\mathbf{e}}{\partial\epsilon}\right) &= \left(\frac{\partial k_0^2}{\partial\epsilon}\right)\mathbf{e}+k_0^2\left(\frac{\partial\mathbf{e}}{\partial\epsilon}\right)
\end{aligned}\end{equation}$$

Here we introduce the left eigenvector, $\psi^\dagger$, which satisfies $\psi^\dagger\mathbf{A} = \psi^\dagger k_0^2$ and $\mathbf{A}^\dagger\psi=\bar{k}_0^2\psi$.

Multiplying from the left gives:
$$\begin{equation}\begin{aligned}
\psi^\dagger\left(\frac{\partial\mathbf{A}}{\partial\epsilon}\right)\mathbf{e}+\psi^\dagger\mathbf{A}\left(\frac{\partial\mathbf{e}}{\partial\epsilon}\right) &= \psi^\dagger\left(\frac{\partial k_0^2}{\partial\epsilon}\right)\mathbf{e}+\psi^\dagger k_0^2\left(\frac{\partial\mathbf{e}}{\partial\epsilon}\right)
\end{aligned}\end{equation}$$

Notice that the second and fourth term cancel out, so we're left with 
$$\begin{equation}\begin{aligned}
\psi^\dagger\left(\frac{\partial\mathbf{A}}{\partial\epsilon}\right)\mathbf{e}&= \psi^\dagger\left(\frac{\partial k_0^2}{\partial\epsilon}\right)\mathbf{e}
\end{aligned}\end{equation}$$

Solving for $\frac{\partial k_0^2}{\partial\epsilon}$:
$$\begin{equation}\begin{aligned}
\frac{\partial k_0^2}{\partial\epsilon}=\frac{\psi^\dagger\left(\frac{\partial\mathbf{A}}{\partial\epsilon}\right)\mathbf{e}}{\psi^\dagger\mathbf{e}}
\end{aligned}\end{equation}$$

Note we have everything needed for $\frac{\partial k_0^2}{\partial\epsilon}$:

1. $\mathbf{e}$ is obtained from the forward eigensolve $\mathbf{A}\mathbf{e}=k_0^2\mathbf{e}$
1. $\psi^\dagger$ is obtained from a second eigensolve $\mathbf{A}^\dagger\psi=\bar{k}_0^2\psi$, then conjugate transposing $\psi$
1. $\frac{\partial \mathbf{A}}{\partial\epsilon}$ is where the geometry enters:

$$\begin{equation}\begin{aligned}
\frac{\partial \mathbf{A}}{\partial\epsilon}&=\frac{\partial}{\partial\epsilon}\left([\epsilon]^{-1}\mathbf{C}_h[\mu]^{-1}\mathbf{C}_e\right)\\
&=\left(\frac{\partial [\epsilon]^{-1}}{\partial\epsilon}\right)\mathbf{C}_h[\mu]^{-1}\mathbf{C}_e\\
&=-[\epsilon]^{-1}\frac{\partial [\epsilon]}{\partial \epsilon}[\epsilon]^{-1} \mathbf{C}_h[\mu]^{-1}\mathbf{C}_e\\
&=-[\epsilon]^{-1}\frac{\partial [\epsilon]}{\partial \epsilon}\mathbf{A}
\end{aligned}\end{equation}$$

Plugging back into our expression for $\frac{\partial k_0^2}{\partial\epsilon}$, we get:
$$\begin{equation}\begin{aligned}
\frac{\partial k_0^2}{\partial\epsilon}&=\frac{\psi^\dagger\left(-[\epsilon]^{-1}\frac{\partial [\epsilon]}{\partial \epsilon}\mathbf{A}\right)\mathbf{e}}{\psi^\dagger\mathbf{e}}\\
&=\frac{-\psi^\dagger[\epsilon]^{-1}\frac{\partial [\epsilon]}{\partial \epsilon}\mathbf{A}\mathbf{e}}{\psi^\dagger\mathbf{e}}
\end{aligned}\end{equation}$$

Note, that since $[\epsilon]$ is a diagonal matrix, $\frac{\partial [\epsilon]}{\partial \epsilon}$ selects each diagonal element $i$ - in our case this is each cell/pixel of the permittivity. Thus, we have:
$$\begin{equation}\begin{aligned}
\frac{\partial k_0^2}{\partial\epsilon_i}=\frac{-\left(\psi^\dagger[\epsilon]^{-1}\right)_i\left(\mathbf{A}\mathbf{e}\right)_i}{\psi^\dagger\mathbf{e}}
\end{aligned}\end{equation}$$

The contribution of each pixel $i$ to the gradient of $k_0^2$ with respect to $\epsilon$.

We can make use of $\mathbf{A}\mathbf{e}=k_0^2\mathbf{e}$ to show explicitly that $\frac{\partial k_0^2}{\partial\epsilon_i}$ is the (weighted) adjoint eigenvector (adjoint electric field) times the forward eigenvector (electric field).
$$\begin{equation}\begin{aligned}
\frac{\partial k_0^2}{\partial\epsilon_i}&=\frac{-\left(\psi^\dagger[\epsilon]^{-1}\right)_i\left(k_0^2\mathbf{e}\right)_i}{\psi^\dagger\mathbf{e}}\\
&=-k_0^2\frac{\left(\psi^\dagger[\epsilon]^{-1}\right)_i\left(\mathbf{e}\right)_i}{\psi^\dagger\mathbf{e}}
\end{aligned}\end{equation}$$

# Eigenvector Adjoint Sensitivity
From the eigenvector (the electric field), $\mathbf{e}$, we want to calculate quantities like modal volume, $V$, flux, far-fields, and collection efficiency, $\eta$. Note that the eigenvector depends on the permittivity distribution, $\epsilon$, so we can write it as $\mathbf{e}(\epsilon)$. Then, a quantity derived from $\mathbf{e}(\epsilon)$ could be written as $g(\mathbf{e}(\epsilon),\epsilon)$ since it depends on both the permittivity distribution, $\epsilon$, and the eigenvector $\mathbf{e}(\epsilon)$.

For the adjoint sensitivity, we want to know how a quantity, $g(\mathbf{e}(\epsilon),\epsilon)$, changes with respect to the permittivity distribution, $\epsilon$. i.e. we want $\frac{d g}{d \epsilon}$. (Function $g$ arguments are left out going forward). Then, we have:
$$\begin{equation}\begin{aligned}
\frac{dg}{d\epsilon}&=\frac{\partial g}{\partial\epsilon} + \frac{\partial g}{\partial \mathbf{e}}\frac{\partial \mathbf{e}}{\partial \epsilon} + \frac{\partial g}{\partial \bar{\mathbf{e}}}\frac{\partial \bar{\mathbf{e}}}{\partial \epsilon} 
\end{aligned}\end{equation}$$

Note the three terms because $\mathbf{e}$ is complex. But because $g$ and $\epsilon$ are real, the expression collapses to:
$$\begin{equation}\begin{aligned}
\frac{dg}{d\epsilon}&=\frac{\partial g}{\partial\epsilon} + 2\mathrm{Re}\left(\frac{\partial g}{\partial \mathbf{e}}\frac{\partial \mathbf{e}}{\partial \epsilon}\right)
\end{aligned}\end{equation}$$

As in the eigenvalue adjoint sensitivity formulation, to find $\frac{\partial g}{\partial \mathbf{e}}\frac{\partial \mathbf{e}}{\partial \epsilon} $, recall the eigenfrequency formulation $\mathbf{A}\mathbf{e}=k_0^2\mathbf{e}$. Then,
$$\begin{equation}\begin{aligned}
\frac{\partial}{\partial\epsilon}(\mathbf{A}\mathbf{e}) &= \frac{\partial}{\partial\epsilon}(k_0^2\mathbf{e})\\
\left(\frac{\partial\mathbf{A}}{\partial\epsilon}\right)\mathbf{e}+\mathbf{A}\left(\frac{\partial\mathbf{e}}{\partial\epsilon}\right) &= \left(\frac{\partial k_0^2}{\partial\epsilon}\right)\mathbf{e}+k_0^2\left(\frac{\partial\mathbf{e}}{\partial\epsilon}\right)
\end{aligned}\end{equation}$$
Let's group the terms:
$$\begin{equation}\begin{aligned}
\mathbf{A}\left(\frac{\partial\mathbf{e}}{\partial\epsilon}\right)-k_0^2\left(\frac{\partial\mathbf{e}}{\partial\epsilon}\right) &= \left(\frac{\partial k_0^2}{\partial\epsilon}\right)\mathbf{e} - \left(\frac{\partial\mathbf{A}}{\partial\epsilon}\right)\mathbf{e}\\
\left[\mathbf{A}-k_0^2\mathbf{I}\right]\frac{\partial\mathbf{e}}{\partial\epsilon}&=\left[\frac{\partial k_0^2}{\partial\epsilon}\mathbf{I}-\frac{\partial\mathbf{A}}{\partial\epsilon}\right]\mathbf{e}
\end{aligned}\end{equation}$$
Notice that we have all the terms on the right side from the eigenvalue adjoint sensitivity!
However, $\left[\mathbf{A}-k_0^2\mathbf{I}\right]$ is singular. This is not an issue because our FOM $g$ is scale-invariant ($\frac{\partial g}{\partial \mathbf{e}}\mathbf{e}=0$).

We can play a nice trick by multiplying by some vector $v^\dagger$, and choosing it such that $v^\dagger\left[\mathbf{A}-k_0^2\mathbf{I}\right]= \frac{\partial g}{\partial \mathbf{e}}$.

Then we have:
$$\begin{equation}\begin{aligned}
v^\dagger\left[\mathbf{A}-k_0^2\mathbf{I}\right]\frac{\partial\mathbf{e}}{\partial\epsilon}&=v^\dagger\left[\frac{\partial k_0^2}{\partial\epsilon}\mathbf{I}-\frac{\partial\mathbf{A}}{\partial\epsilon}\right]\mathbf{e}\\
\frac{\partial g}{\partial \mathbf{e}}\frac{\partial\mathbf{e}}{\partial\epsilon}&=v^\dagger\left[\frac{\partial k_0^2}{\partial\epsilon}\mathbf{I}-\frac{\partial\mathbf{A}}{\partial\epsilon}\right]\mathbf{e}
\end{aligned}\end{equation}$$

So then $\frac{d g}{d \epsilon}$ becomes:
$$\begin{equation}\begin{aligned}
\frac{dg}{d\epsilon}&=\frac{\partial g}{\partial\epsilon} + 2\mathrm{Re}\left(v^\dagger\left[\frac{\partial k_0^2}{\partial\epsilon}\mathbf{I}-\frac{\partial\mathbf{A}}{\partial\epsilon}\right]\mathbf{e}\right)
\end{aligned}\end{equation}$$
Now instead of having to find $\frac{\partial e}{\partial\epsilon}$ (expensive) we just need $v$!

From $v^\dagger\left[\mathbf{A}-k_0^2\mathbf{I}\right]= \frac{\partial g}{\partial \mathbf{e}}$ we can take the conjugate transpose to get $\left[\mathbf{A}-k_0^2\mathbf{I}\right]^\dagger v= \left(\frac{\partial g}{\partial \mathbf{e}}\right)^\dagger$.

We've taken this as far as we can go. To find $v$ we will need an adjoint source $\left(\frac{\partial g}{\partial \mathbf{e}}\right)^\dagger$ for **each** FOM.
## Modal Volume, $V$
We want to find how the modal volume, $V$, changes with respect to the permittivity distribution, $\epsilon$, i.e. we want $\frac{d V}{d\epsilon}$.

From above,
$$\begin{equation}\begin{aligned}
\frac{d V}{d\epsilon}=\frac{\partial V}{\partial\epsilon} + 2\mathrm{Re}\left(v^\dagger\left[\frac{\partial k_0^2}{\partial\epsilon}\mathbf{I}-\frac{\partial\mathbf{A}}{\partial\epsilon}\right]\mathbf{e}\right)
\end{aligned}\end{equation}$$
and
$$\begin{equation}\begin{aligned}
\left[\mathbf{A}-k_0^2\mathbf{I}\right]^\dagger v= \left(\frac{\partial V}{\partial e}\right)^\dagger
\end{aligned}\end{equation}$$

Notice that we only need $\frac{\partial V}{\partial\epsilon}$, and $\left(\frac{\partial V}{\partial e}\right)^\dagger$, both of which depend on our definition of $V$.

### Definition: quasinormal-mode volume at the emitter
The cavity mode leaks, so its complex eigenvalue makes the outgoing field grow with distance, and the energy $\int\epsilon|\mathbf{E}|^2\mathrm{dV}$ has no finite total: it keeps counting radiated energy as the region grows. The quasinormal-mode (QNM) volume (Sauvan et al., PRL 110, 237401 (2013)) replaces the energy with the non-conjugate product,
$$\begin{equation}\begin{aligned}
\tilde{V}=\frac{\int\left(\epsilon\,\mathbf{E}\cdot\mathbf{E}-\mu\,\mathbf{H}\cdot\mathbf{H}\right)\mathrm{d}\tilde{V}}{2\,\epsilon(\mathbf{r}_0)\left[\mathbf{E}(\mathbf{r}_0)\cdot\hat{\mathbf{u}}\right]^2}=\frac{\int\epsilon\,\mathbf{E}\cdot\mathbf{E}\,\mathrm{d}\tilde{V}}{\epsilon(\mathbf{r}_0)\left[\mathbf{E}(\mathbf{r}_0)\cdot\hat{\mathbf{u}}\right]^2},
\end{aligned}\end{equation}$$
over the whole domain including the PML, in its stretched coordinates $\mathrm{d}\tilde{V}=2\pi\tilde{\rho}\,S_\rho S_z\,\mathrm{d}\rho\,\mathrm{d}z$, where the outgoing field decays and the integral converges, independent of the PML. The electric and magnetic halves are equal for an eigenmode ($\nabla\times\nabla\times\mathbf{E}=\tilde{k}^2\epsilon\mathbf{E}$ and integration by parts), so we keep the electric one. $\mathbf{r}_0$ is the emitter, by default on the axis at the slab's mid-plane, and $\hat{\mathbf{u}}$ its dipole orientation. $\tilde{V}$ is complex; the Purcell factor of the resonance at the emitter is
$$\begin{equation}\begin{aligned}
F_p=\frac{3}{4\pi^2}\,Q\left(\frac{\lambda}{n}\right)^3\mathrm{Re}\left(\frac{1}{\tilde{V}}\right),\qquad V\equiv\frac{1}{\mathrm{Re}(1/\tilde{V})},
\end{aligned}\end{equation}$$
so $V$ is the real volume in $F_p=\frac{3}{4\pi^2}Q/V$ (in $(\lambda/n)^3$, $n$ at the emitter). At high $Q$, $\mathrm{Im}\,\tilde{V}\to0$ and $V$ approaches the energy volume of the near field. $F_p$ is the resonant part of the emitter's LDOS; the driven-dipole LDOS adds the non-resonant background.

### Discretized, $m=\pm1$
A single $e^{im\phi}$ harmonic has $\mathbf{E}\cdot\mathbf{E}\propto e^{2im\phi}$, which integrates to zero over $\phi$, so the product pairs the mode with its mirror ($-m$) partner: $E_\phi\to-E_\phi$. On the Yee grid each component $c\in\{\rho,\phi,z\}$ at node $i$ carries its stretched node volume $W_{c,i}$ (per $2\pi$), with the partner's minus sign on $E_\phi$ — the same weight that makes $\mathbf{W}\mathbf{C}_h\mathbf{C}_e$ complex-symmetric, so the left eigenvector is $\psi\propto\overline{\mathbf{W}[\epsilon]\mathbf{e}}$. Then
$$\begin{equation}\begin{aligned}
N=2\pi\sum_{c,i}W_{c,i}\,\epsilon_{c,i}\,E_{c,i}^2,\qquad \tilde{V}=\frac{N}{E_0},
\end{aligned}\end{equation}$$
where $N/2\pi$ is the denominator $\psi^\dagger\mathbf{e}$ of $\frac{\partial k_0^2}{\partial\epsilon}$ (up to $\psi$'s scale). On the axis the linear dipole's standing wave has $\epsilon\,\mathbf{E}\cdot\mathbf{E}=(\epsilon_{\rho\rho}+\epsilon_{\phi\phi})E_\rho^2$; with the emitter at height $z_0$ between $E_\rho$'s axis nodes $j$ and $j+1$ (weights $1-s$, $s$),
$$\begin{equation}\begin{aligned}
E_0=(1-s)F_j+sF_{j+1},\qquad F_j=\left(\epsilon_{\rho\rho,(1,j)}+\epsilon_{\phi\phi,(1,j)}\right)E_{\rho,(1,j)}^2.
\end{aligned}\end{equation}$$

### Derivatives
$\tilde{V}$ has no conjugates: it is holomorphic in $\mathbf{e}$ and in $\epsilon$. It is also homogeneous of degree 0 in $\mathbf{e}$, so $\frac{\partial\tilde{V}}{\partial\mathbf{e}}\,\mathbf{e}=0$ and the eigenvector's scale and phase drop out. With $E_{c,j}$ any node,
$$\begin{equation}\begin{aligned}
\frac{\partial\tilde{V}}{\partial E_{c,j}}&=\frac{4\pi W_{c,j}\,\epsilon_{c,j}E_{c,j}}{E_0}-\frac{N}{E_0^2}\frac{\partial E_0}{\partial E_{c,j}},\\
\frac{\partial\tilde{V}}{\partial\epsilon_{c,j}}&=\frac{2\pi W_{c,j}\,E_{c,j}^2}{E_0}-\frac{N}{E_0^2}\frac{\partial E_0}{\partial\epsilon_{c,j}},
\end{aligned}\end{equation}$$
where $E_0$ depends only on the two axis nodes: $\frac{\partial E_0}{\partial E_{\rho,(1,j)}}=2(1-s)(\epsilon_{\rho\rho}+\epsilon_{\phi\phi})_{(1,j)}E_{\rho,(1,j)}$ and $\frac{\partial E_0}{\partial\epsilon_{\rho\rho,(1,j)}}=\frac{\partial E_0}{\partial\epsilon_{\phi\phi,(1,j)}}=(1-s)E_{\rho,(1,j)}^2$ (and the same with $s$ at $j+1$).

$V=1/\mathrm{Re}(1/\tilde{V})$ is real, with
$$\begin{equation}\begin{aligned}
dV=\mathrm{Re}\left(c\,d\tilde{V}\right),\qquad c=\frac{V^2}{\tilde{V}^2},
\end{aligned}\end{equation}$$
so in the form above the adjoint source and the explicit term are
$$\begin{equation}\begin{aligned}
\frac{\partial V}{\partial\mathbf{e}}=\frac{c}{2}\frac{\partial\tilde{V}}{\partial\mathbf{e}},\qquad \frac{\partial V}{\partial\epsilon}=\mathrm{Re}\left(c\,\frac{\partial\tilde{V}}{\partial\epsilon}\right).
\end{aligned}\end{equation}$$
When the slab thickness $t$ is optimized, the default emitter $z_0=z_{\mathrm{bot}}+t/2$ moves with it, adding $\frac{\partial V}{\partial t}\mathrel{+}=\frac{1}{2}\mathrm{Re}\left(c\,\frac{\partial\tilde{V}}{\partial z_0}\right)$, with $\frac{\partial\tilde{V}}{\partial z_0}=-\frac{N}{E_0^2}\frac{F_{j+1}-F_j}{z_{j+1}-z_j}$. Finally, in units of $(\lambda/n)^3$ the resonance wavelength enters too: $\frac{d}{dp}\frac{V}{(\lambda/n)^3}=\frac{1}{(\lambda/n)^3}\frac{dV}{dp}-\frac{3V}{\lambda(\lambda/n)^3}\frac{d\lambda}{dp}$.

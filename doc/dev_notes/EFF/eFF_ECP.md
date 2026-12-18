# Non-adiabatic Dynamics Modeling Framework for Materials in Extreme Conditions

## Key Equations and Concepts 

extracted from 
1. Xiao, H., Jaramillo-Botero, A., Theofanis, P. L. & Goddard, W. A., III. Non-adiabatic dynamics modeling framework for materials in extreme conditions. Mechanics of Materials 90, 243–252 (2015).
http://dx.doi.org/10.1016/j.mechmat.2015.02.008


### 1. Wave Function for an Electron in eFF
The wave function for an electron in the electron force field (eFF) is represented as a product of exponential functions:

\[ \Psi\left(\vec{r}_{i}\right) \propto \prod_{i} \exp \left[-\left(\frac{1}{\bar{s}_{i}^{2}}-\frac{2 p_{i}, \hat{i}}{\bar{s}_{i}} \cdot \hat{n}\right)\left(\vec{r}_{i}-\vec{x}_{i}\right)^{2}\right] \exp \left[\frac{i}{\hbar} \vec{p}_{i} \cdot \vec{r}_{i}\right] \]

- \(\vec{r}_{i}\): Position of the electron
- \(\vec{x}_{i}\): Center of the Gaussian wave packet
- \(\bar{s}_{i}\): Size of the wave packet
- \(\vec{p}_{i}\): Momentum of the electron

### 2. Total Energy Expression for eFF
The total energy of the system in eFF includes interactions between nuclei, electrons, and various energy contributions:

\[ U(R, r, s, \sigma) = E_{N N}\left(R_{N N}\right) + E_{N e}\left(R_{N e}, s\right) + E_{e e}\left(r_{e e}, s\right) + E_{K E}(s) + E_{P R}(\sigma, s) \]

- \(E_{NN}\): Nucleus-nucleus interaction energy
- \(E_{Ne}\): Nucleus-electron interaction energy
- \(E_{ee}\): Electron-electron interaction energy
- \(E_{KE}\): Kinetic energy of electrons
- \(E_{PR}\): Pauli repulsion potential

### 3. Energy Expressions for Interactions with Pseudocore
The interactions between the pseudocore and electrons, nuclei, and other pseudocores are given by:

\[ E_{\text{core-elec}} = \sum_{i, j} \frac{Z_{i} Z_{j}}{R_{i j}} \text{erf}\left(\frac{\sqrt{2} R_{i j}}{\sqrt{s_{\text{core}, i}^{2}+s_{\text{elec}, j}^{2}}}\right) \]

\[ E_{\text{core-nuc}} = \sum_{i, j} \frac{Z_{i} Z_{j}}{R_{i j}} \text{erf}\left(\frac{\sqrt{2} R_{i j}}{\sqrt{s_{\text{core}, j}^{2}}}\right) \]

\[ E_{\text{core-core}} = \sum_{i<j} \frac{Z_{i} Z_{j}}{R_{i j}} \text{erf}\left(\frac{\sqrt{2} R_{i j}}{\sqrt{s_{\text{core}, i}^{2}+s_{\text{core}, j}^{2}}}\right) \]

- \(Z\): Particle charge
- \(R_{ij}\): Distance between particles
- \(s_{\text{core}}\): Size of the pseudocore
- \(s_{\text{elec}}\): Size of the electron

### 4. Pauli Potential for \(s-s\) Interaction
The Pauli repulsion potential for \(s-s\) interaction is given by:

\[ E_{PR_{s-s}} = \mathbf{a} \exp\left(-\frac{\mathbf{b} r^2}{\mathbf{c} + s^2}\right) \]

- \(\mathbf{a}\): Amplitude of the pseudocore wave function
- \(\mathbf{b}\): Decay factor of the pseudocore wave function
- \(\mathbf{c}\): Effective pseudocore particle size
- \(r\): Distance between the \(s\)-type pseudocore and an interacting \(s\)-type valence electron
- \(s\): Size of the valence electron

### 5. Pauli Potential for \(s-p\) Interaction
The Pauli repulsion potential for \(s-p\) interaction is given by:

\[ E_{PR_{s-p}} = \mathbf{a} \left(\frac{2}{\mathbf{b} / s + s / \mathbf{b}}\right)^5 (r - \mathbf{c}s)^2 \exp\left(-\frac{\mathbf{d}(r - \mathbf{c}s)^2}{\mathbf{e} + s^2}\right) \]

- \(\mathbf{a}\): Amplitude of the pseudocore wave function
- \(\mathbf{b}\): Second effective size that adjusts the overlap amplitude
- \(\mathbf{c}\): Off-center measure
- \(\mathbf{d}\): Decay factor of the pseudocore wave function
- \(\mathbf{e}\): Effective pseudocore particle size
- \(r\): Distance between the \(s\)-type pseudocore and the \(s\)-type Gaussian representing one of the lobes of a \(p\)-type valence electron
- \(s\): Size of the valence electron

### 6. Gaussian Wave Function for an Electron
The Gaussian wave function for an electron is:

\[ \phi_1(\vec{r}) = \left(\frac{\sqrt{2}}{\sqrt{\pi} s_1}\right)^{3/2} \exp\left[-\frac{(\vec{r} - \vec{r}_1)^2}{s_1^2}\right] \]

- \(s_1\): Size of the wave packet
- \(\vec{r}_1\): Position of the center of the wave packet

### 7. Square of Overlap between \(s\)-type Gaussian Wave Packets
The square of the overlap between two \(s\)-type Gaussian wave packets is:

\[ S^2 = \left(\frac{2}{s_1 / s_2 + s_2 / s_1}\right)^3 \exp\left[-\frac{2r_{12}^2}{s_1^2 + s_2^2}\right] \]

- \(s_1, s_2\): Sizes of the wave packets
- \(r_{12}\): Distance between the centers of the wave packets

### 8. Wave Function for a \(p\)-type Gaussian Wave Packet
The wave function for a \(p\)-type Gaussian wave packet is:

\[ \phi_2(\vec{r}) = \left(\frac{\sqrt{2}}{\sqrt{\pi} s_1}\right)^{3/2} \frac{2}{s_2} (\vec{r} - \vec{r}_2) \exp\left[-\frac{(\vec{r} - \vec{r}_2)^2}{s_2^2}\right] \]

- \(s_2\): Size of the wave packet
- \(\vec{r}_2\): Position of the center of the wave packet

### 9. Square of Overlap between \(s\)-type and \(p\)-type Gaussian Wave Packets
The square of the overlap between an \(s\)-type and a \(p\)-type Gaussian wave packet is:

\[ S^2 = \left(\frac{2}{s_1 / s_2 + s_2 / s_1}\right)^5 \frac{r_{12}^2}{s_1^2} \exp\left[-\frac{2r_{12}^2}{s_1^2 + s_2^2}\right] \]

- \(s_1, s_2\): Sizes of the wave packets
- \(r_{12}\): Distance between the centers of the wave packets

### 10. Modified Square of Overlap for \(s-p\) Interaction
The modified square of the overlap for \(s-p\) interaction is:

\[ S^2 = \left(\frac{2}{s_1 / s_2 + s_2 / s_1}\right)^5 \frac{r_{12} - s_2 / \sqrt{2}}{s_1^2} \exp\left[-\frac{2\left(r_{12} - s_2 / \sqrt{2}\right)^2}{s_1^2 + s_2^2}\right] \]

- \(s_1, s_2\): Sizes of the wave packets
- \(r_{12}\): Distance between the centers of the wave packets

### 11. Pauli Potential for \(s-s\) Interaction
The Pauli repulsion potential for \(s-s\) interaction is:

\[ E_{PR_{s-s}} = a \left(\frac{2}{s_1 / s_2 + s_2 / s_1}\right)^3 \exp\left[-\frac{2r_{12}^2}{s_1^2 + s_2^2}\right] \]

- \(a\): Amplitude of the pseudocore wave function
- \(s_1, s_2\): Sizes of the wave packets
- \(r_{12}\): Distance between the centers of the wave packets

### 12. Pauli Potential for \(s-p\) Interaction
The Pauli repulsion potential for \(s-p\) interaction is:

\[ E_{PR_{s-p}} = a \left(\frac{2}{s_1 / s_2 + s_2 / s_1}\right)^5 \frac{r_{12} - s_2 / \sqrt{2}}{s_1^2} \exp\left[-\frac{2\left(r_{12} - s_2 / \sqrt{2}\right)^2}{s_1^2 + s_2^2}\right] \]

- \(a\): Amplitude of the pseudocore wave function
- \(s_1, s_2\): Sizes of the wave packets
- \(r_{12}\): Distance between the centers of the wave packets

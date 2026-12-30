# Generating Space-Group Symmetry TOML Files

**Author:** Junhao Chen

Many XDiag applications—such as the [tower of states on the square lattice](tos_square_Heisenberg.md) and the [$J_1$-$J_2$ triangular lattice](tos_triangular.md)—load interactions, space-group permutations, and irreducible representations from a `.toml` model file using `FileToml`, `read_opsum`, `read_permutation_group`, and `read_representation`. This tutorial explains the mathematical recipe behind those TOML files and provides a self-contained C++ generator that builds, serializes, reloads, and verifies symmetry files against full exact diagonalization for:

1. A **1D periodic Heisenberg chain** ($N = 10$) with the full dihedral space group $D_{10} = C_{10} \rtimes C_2$ (translations and spatial inversion), extending the [ground-state correlators example](spinhalf_chain_gs_corr_symmetries.md) to a full TOML workflow.
2. A **2D tilted square lattice** ($N = 8$, torus $T = ((2,2),(2,-2))$) with rotational point group $C_4$, exercising $C_4$, $C_2$, and $C_1$ little groups.
3. **2D triangular lattices**: a $C_6$-symmetric $N = 12$ cluster ($T = ((4,-2),(2,2))$) exercising every subgroup $C_6, C_3, C_2, C_1$, and the $N = 18$ tilted $J_1$-$J_2$ cluster ($T = ((1,4),(4,-2))$) from `examples/tos_triangular`, whose simulation torus reduces the infinite-lattice $C_6$ symmetry to $C_2$.

## Finite Simulation Tori and Space Groups

A periodic 2D Bravais cluster is defined by primitive lattice vectors $\mathbf{a}_1, \mathbf{a}_2 \in \mathbb{R}^2$ and an integer $2 \times 2$ **simulation torus matrix** $T$ whose rows express the periodic boundary vectors in the Bravais basis:

$$
\mathbf{t}_1 = T_{00}\mathbf{a}_1 + T_{01}\mathbf{a}_2, \qquad
\mathbf{t}_2 = T_{10}\mathbf{a}_1 + T_{11}\mathbf{a}_2, \qquad
N = |\det T|.
$$

Writing $\tilde{T} = \operatorname{sgn}(\det T)\operatorname{adj}(T)$ so that $T\tilde{T} = N I$, two integer Bravais coordinates $\mathbf{n}, \mathbf{n}' \in \mathbb{Z}^2$ identify the same torus site if and only if

$$
\mathbf{n}^\mathsf{T}\tilde{T} \equiv (\mathbf{n}')^\mathsf{T}\tilde{T} \pmod{N}.
$$

This exact integer congruence avoids floating-point rounding when enumerating sites, constructing neighbor bonds, and testing point-group compatibility: a unimodular integer point-group matrix $R \in \operatorname{GL}(2,\mathbb{Z})$ preserves the finite cluster if and only if $(R\mathbf{t}_1)^\mathsf{T}\tilde{T} \equiv \mathbf{0}$ and $(R\mathbf{t}_2)^\mathsf{T}\tilde{T} \equiv \mathbf{0} \pmod{N}$. For example, the $N = 18$ tilted triangular torus $T = ((1,4),(4,-2))$ breaks sixfold rotations and retains only $C_2 = \{I, -I\}$.

Each space-group element $g = (\mathbf{d}, R)$ consists of a torus-preserving point-group operation $R \in P_{\text{torus}}$ followed by a lattice translation $\mathbf{d}$, acting on site coordinates as

$$
\mathbf{r}_{p_g(i)} \equiv R\,\mathbf{r}_i + \mathbf{d} \pmod{\mathbf{t}_1, \mathbf{t}_2}.
$$

Under XDiag's permutation composition $(p_1 * p_2)[i] = p_1[p_2[i]]$, these $N \cdot |P_{\text{torus}}|$ permutations form a closed finite group $G$.

## Momentum Stars, Little Groups, and 1D Irreps

Allowed wavevectors $\mathbf{k} = \frac{q_1}{N}\mathbf{b}_1 + \frac{q_2}{N}\mathbf{b}_2$ satisfy $\mathbf{k}\cdot\mathbf{t}_\alpha \in 2\pi\mathbb{Z}$, which corresponds to the $N$ integer tuples $\mathbf{q} = (\tilde{T}\mathbf{m}) \bmod N$. A point-group operation $R$ maps $\mathbf{q} \mapsto (R^{-\mathsf{T}}\mathbf{q}) \bmod N$. Partitioning the $N$ momenta into orbits (**stars**) under $P_{\text{torus}}$ yields the irreducible Brillouin zone representatives; every momentum in a star produces an identical spectrum, so each representative enters the full Hilbert space with multiplicity $|\operatorname{Star}(\mathbf{k})|$.

The **little point group** $P_{\mathbf{k}} = \{R \in P_{\text{torus}} : R^{-\mathsf{T}}\mathbf{q} \equiv \mathbf{q} \pmod{N}\}$ generates the little space group $G_{\mathbf{k}} = \mathcal{T} \rtimes P_{\mathbf{k}} \le G$. Because XDiag's `Representation` represents **one-dimensional** characters $\chi : G_{\mathbf{k}} \to U(1)$, non-abelian dihedral groups such as $D_4$ or $D_6$ possess 2D $E$-type irreps that cannot be captured by 1D characters alone. Restricting to the abelian **cyclic rotational subgroup** ($C_4 \subset D_4$ on the square lattice, $C_6 \subset D_6$ on the triangular lattice—as in `square.32.J1.fsl.pbc.toml`) ensures that every little point group $P_{\mathbf{k}} \cong C_d$ is cyclic and abelian. Its $d$ one-dimensional characters split any 2D $E$ doublet into complex-conjugate 1D pairs (`Ea`, `Eb`), giving exact characters

$$
\chi_{\mathbf{k},\ell}(\mathbf{d}, r^j) =
\exp\!\left(2\pi i \left[\frac{\mathbf{q}\cdot\mathbf{d}}{N} + \frac{\ell j}{d}\right]\right),
\qquad \ell \in \{0, \dots, d-1\},
$$

whose star-weighted direct sum recovers **100% of the full Hilbert space** with zero missing states.

## TOML Schema Used by XDiag

Each generated `.toml` file follows the exact schema read by `read_opsum`, `read_permutation_group`, and `read_representation`:

- `Coordinates`: optional $N \times 2$ array of Cartesian site coordinates.
- `Interactions`: array of bond entries `['J1', 'SdotS', i, j]` (0-indexed sites). Iterating over all sites $i$ and a half-shell of positive bond displacements $\Delta^+_s$ preserves uniform coordination even when $2\mathbf{d} \equiv \mathbf{0} \pmod{T}$ wraps across the torus (as occurs for the $J_2$ displacement $(2,-1)$ along $\mathbf{t}_2 = (4,-2)$ on the $N=18$ cluster).
- `Symmetries`: $|G| \times N$ integer matrix whose rows are the permutations $p_g$.
- `[<k_label>.C<d>.<irrep>]`: one TOML table per irreducible representation containing:
  - `characters`: array of `[re, im]` pairs for each symmetry in the little group $G_{\mathbf{k}}$.
  - `allowed_symmetries`: 0-based row indices into `Symmetries` selecting the subgroup $G_{\mathbf{k}} \le G$. When omitted, `read_representation` assumes all rows of `Symmetries` are included.
  - `momentum`: reduced wavevector in the first Brillouin zone (metadata for analysis and plotting).

Note that `examples/tos_triangular/triangular.18.10418.J1J2.sublattices.tsl.toml` keeps a half-plane wedge of 12 momenta (14 irreps, retaining the inversion-related pairs `K0`/`K1` and `Z0`/`Z1` for plotting convenience), whereas exact orbit partitioning under $C_2$ yields the minimal 10 momentum stars (12 irreps) so that $\sum_{\rho} |\operatorname{Star}(\mathbf{k}_\rho)|\dim(\mathcal{H}_\rho) = \dim(\mathcal{H})$ with no double counting.

## Complete C++ Example

=== "C++"
	```c++
	--8<-- "examples/symmetry_toml_generation/main.cpp"
	```

## Expected Output

Running `./build/examples/symmetry_toml_generation` writes all four TOML files (`chain_10_symmetries.toml`, `square_8_symmetries.toml`, `triangular_12_symmetries.toml`, `triangular_18_J1J2_symmetries.toml`), reloads them with `FileToml`, and verifies every eigenvalue against unsymmetrized full exact diagonalization:

```text
Part 1 - 1D chain (N=10, |G|=20, irreps=8):
  TOML file        : chain_10_symmetries.toml
  Full dim / max   : 252 -> 25
  Ground state     : -4.515446354492 (irrep kpi.C2.A)
  GS correlator    : 0.129800008759 (|diff| = 1.84e-09)
  Max spectrum diff: 1.73e-14
Part 2 - 2D square (N=8, |P|=4, |G|=32, irreps=11):
  TOML file        : square_8_symmetries.toml
  Full dim / max   : 70 -> 8
  Ground state     : -6.000000000000 (irrep Gamma.C4.A)
  Max spectrum diff: 7.99e-15
Part 3a - 2D triangular (N=12, |P|=6, |G|=72, irreps=12):
  TOML file        : triangular_12_symmetries.toml
  Full dim / max   : 924 -> 75
  Ground state     : -7.323961625255 (irrep Gamma.C6.A)
  Max spectrum diff: 4.13e-14
Part 3b - 2D tilted J1-J2 triangular (N=18, |P|=2, |G|=36, irreps=12):
  TOML file        : triangular_18_J1J2_symmetries.toml
  Full dim / max   : 153 -> 9 (N_up = 2)
  Lowest energy    : 6.009499575091 (irrep Gamma.C2.A)
  Max spectrum diff: 3.02e-14
```

## References

<a id="1" href="https://arxiv.org/abs/1704.08622">[1]</a>
Alexander Wietek, Michael Schuler, and Andreas M. Läuchli, *Studying Continuous Symmetry Breaking using Energy Level Spectroscopy*, arXiv:1704.08622 (2017).

<a id="2" href="https://arxiv.org/abs/1804.05028">[2]</a>
Alexander Wietek and Andreas M. Läuchli, *Sublattice coding algorithm and distributed memory parallelization for large-scale exact diagonalizations of quantum many-body systems*, Phys. Rev. E **98**, 033309 (2018), doi:10.1103/PhysRevE.98.033309.

<a id="3" href="https://arxiv.org/abs/2210.03511">[3]</a>
Alexander Wietek, *Topological States of Matter in Frustrated Quantum Magnetism*, arXiv:2210.03511 (2022).

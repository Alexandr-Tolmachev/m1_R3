# Dense Sets Avoiding Unit Distances in Three Dimensions

Alexander Tolmachev · [Paper (PDF)](paper.pdf)

## Main result

How much of three-dimensional space can a measurable set occupy if no two of its points are exactly one unit apart? Write $m_1(\mathbb{R}^3)$ for the supremum of the upper densities of such sets. Theorem 3 constructs an open periodic set proving

$$
m_1(\mathbb{R}^3) \ge 0.099453352.
$$

Belova and Voronov certified a lower bound of **0.0990344**. Here a convex polytope and its central reflection alternate between triangular layers. With standard hexagonal close-packed centres, the certified density is at least **0.099435444**. Adjusting the distance between layers raises the bound to **0.099453352**.

![Convex component and a vertical section through two adjacent layers, with a gap of width one](component-and-gap.png)

*Figure 2 from the paper. Left: the convex component used in the modified layers. Right: a vertical section through the component and its reflected neighbour. The dashed lines mark the facing cuts; the arrow shows their separation of one unit.*

Theorem 4 explains a limit of the classical construction. Under the prescribed midpoint gaps, the Payne–Coulson density is optimal for periodic close-packed layers if every convex component fits in a ball of radius one half. For face-centred cubic centres, a diameter bound of one already suffices for the same conclusion.

## Run the certificates

With Git and Python 3.10 or later installed, run the following in a terminal to clone the repository and reproduce the checks in Appendix A.1 of the paper.

~~~sh
git clone https://github.com/Alexandr-Tolmachev/m1_R3.git
cd m1_R3
python3 reproduce.py
~~~

The checks run offline using the Python standard library, the included inputs and integer arithmetic. Leave Python assertions enabled (the default).

To run a single check, use one of these commands.

| Command | Input and computation | Expected outcome |
|---|---|---|
| `python3 reproduce.py compact` | Read `compact-ab.txt.gz` and verify geometry and volume. | Exactly 2,310,175 pairs checked. The maximum weighted squared distance is 999962513398. The certified density is at least 0.099040560. |
| `python3 reproduce.py regenerate` | Select the compact witness from `data/ab.txt.gz` with stride 8 and order 5. Compare with `compact-ab.txt.gz` and run the compact check on the regenerated points. | Identical decompressed coordinates and the same density bound. |
| `python3 reproduce.py hcp` | Check `data/hcp.txt.gz` and the six-point circumradius comparison in Appendix B. | Density at least 0.099435444 and squared circumradius at least 1968673785319/7200000000000 > 3/11. |
| `python3 reproduce.py ab` | Check `data/ab.txt.gz` and the density ratio with body and spacing fixed, comparing H = 632654 and H = 639666 at D = 1918998. | Density at least 0.099453352 and density ratio 319833/316327. |

Running `python3 reproduce.py` performs the regeneration, HCP and AB checks. The compact check takes roughly one second on a typical desktop. Allow several minutes for the two full diameter checks. A failed comparison exits with a nonzero status.

| Input | Points | 12 times certified inner volume | Density bound rounded down |
|---|---:|---:|---:|
| `data/hcp.txt.gz` | 157528 | 1390068624239629204 | 0.099435444 |
| `data/ab.txt.gz` | 160229 | 1390227841538526396 | 0.099453352 |
| `compact-ab.txt.gz` | 2150 | 1384457542176896584 | 0.099040560 |

## What the checks certify

Each decompressed input starts with four integers S, D, H, k. Each of the k section blocks gives a height and a point count, followed by that many x,y pairs. The parser checks the block lengths, increasing heights and the divisibility of D by six. The volume routine checks positive planar hull areas. Two positive-area sections at different heights imply a full-dimensional hull. The full checks verify the two compressed input digests, the diameter, the twelve separating inequalities, the radius and the distant-center bounds. `prism_certificate.py` computes twice the areas of planar hulls and their Minkowski sums. These areas determine the volume of the union of inner prismatoids. The driver compares the computed results to the table after the calculation. `verify.py` also retains a standalone check of an alternative, weaker volume estimate using the reference values in `certificates.json`.

The deterministic compact construction selects extreme points in primitive integer directions of infinity norm at most five at every eighth height, including the endpoints. The fixed-body comparison reuses the certified separating planes while increasing the height to D/3. The scripts start from the supplied coordinate lists, which define the two full constructions. The exploratory search that produced those lists is described in the paper, and the exact certificates start from its supplied outputs.

## Independent checks (Appendix A.3 and Appendix B)

~~~sh
python3 -m unittest -v
python3 check_radius.py
g++ -std=c++17 -O3 -fopenmp-simd exhaustive.cpp -o exhaustive
gzip -dc data/hcp.txt.gz | ./exhaustive
gzip -dc data/ab.txt.gz | ./exhaustive
~~~

The standalone circumradius check verifies membership of the six points in the standard-HCP input and checks the integer sum 9843368926595 over their 15 unordered pairs.

The C++ runs compute the maximum weighted squared distance by enumerating each pair. The expected maxima are 999962457631 for HCP and 999962513398 for AB. All coordinates are within one million in magnitude. The weighted sum of squares of coordinate differences is thus at most 40 trillion and fits in a signed 64-bit integer.

An additional volume check reconstructs the planar hulls and evaluates mixed areas from edge supports using NumPy. It produces all three numerators in the table.

~~~sh
python3 verify_mixed_area.py data/hcp.txt.gz data/ab.txt.gz compact-ab.txt.gz
~~~

## Regenerate the figures

The two scripts render the neighbor diagram and support plot, then the convex component and the unit-width strip in a vertical section. The rendering steps use floating point. The certificates above use the original integers. The commands were tested with NumPy 2.3.5, Matplotlib 3.10.8 and SciPy 1.17.0.

~~~sh
python3 make_figure.py
python3 make_geometry_figure.py
~~~

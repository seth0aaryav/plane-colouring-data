# An exact obstruction for centred two-copy rotations

Let $P$ be either of the published open-disk point sets 4H4 or 5H4. If $z=e^{i\theta}$ and $2\cos\theta\in\mathbb Q(\sqrt{33})$, then the complete unit-distance graph on $P\cup zP$ has a proper 4-colouring. The larger of the two point sets has 111,697 vertices. The conclusion concerns this two-copy construction about the common origin and this class of rotation parameters. [Point sets and gadget notation](../README.md).

## The arithmetic colourings

Write $F=\mathbb Q(\sqrt{33})$ and $K=F(i\sqrt3)$. Put $w=(1+i\sqrt3)/2$ and $\eta=(1+\sqrt{33})/2$. The polynomial $X^2-X-8$ for $\eta$ has simple roots 0 and 1 modulo 2. The two lifts give embeddings of $F$ into $\mathbb Q_2$. In each embedding, adjoining $w$ gives the unramified quadratic extension with residue field $\mathbb F_4$, since $X^2-X+1$ is irreducible modulo 2. Complex conjugation fixes $F$ and sends $w$ to $1-w$, so it preserves either valuation on $K$.

The point files have coefficients in $\mathbb Z_{(2)}$ in the basis $1,w,\eta,w\eta$. Each residue map therefore colours the points with four colours. A unit displacement $u\in K$ satisfies $u\bar u=1$, hence its valuation is zero and its residue is nonzero. This proves that each of the two residue colourings respects every internal unit edge. If $z\in K$, the same norm identity gives valuation zero for $z$. Both layers are then integral at either prime, and one residue map colours their whole union. [Arithmetic structure and flip colourings](../../structure/README.md).

## Reducing the other rotations to a finite list

Take $t=2\operatorname{Re}(z)\in F$ and $z\notin K$. Write $\overline p q=A+i\sqrt3 B$ with $A,B\in F$. The equation $|p-zq|=1$ has cross term

$$
2\operatorname{Re}(\overline p zq)=tA\mp\sqrt{3(4-t^2)}B.
$$

The radical lies outside $F$, since its membership in $F$ would put $z$ in $K$. The other quantities in the edge equation lie in $F$, so $B=0$. Thus every cross edge comes from two collinear nonzero points and its parameter is

$$
t=\frac{|p|^2+|q|^2-1}{\operatorname{Re}(\overline p q)}.
$$

The denominator is nonzero for collinear nonzero points. The checker groups the points by their exact line through the origin and enumerates all unordered pairs on each line, including repeated points. It checks both orderings of each distinct pair. For $z\notin K$, the origin is the only possible shared point, and it is isolated because both layers lie strictly inside the unit disk.

For each parameter in the finite list the checker tests the two residue maps for each layer and the 24 relative permutations of the four colours. This gives 96 choices. At least one choice survives all the enumerated cross edges at every parameter. If a parameter lies outside the list and $z\notin K$, there are no cross edges. The two rotation signs give the same collinear cross-edge test.

## Replay

Run from the repository root with Python 3.10 or later. The checker uses exact rational arithmetic and the standard library.

```sh
python3 -I r5/rotations/check_pairs.py r5/points/4H4_open.txt
python3 -I r5/rotations/check_pairs.py r5/points/5H4_open.txt
```

| Open point set | Unordered collinear pairs | Parameters with $\lvert t\rvert<2$ and a collinear cross edge | Parameters with all 96 choices excluded |
|---|---:|---:|---:|
| 4H4 | 189,840 | 6,632 | 0 |
| 5H4 | 561,564 | 22,900 | 0 |

For both sets, the known spindle parameter $t=47/64$ gives six ordered cross pairs on the open points. The parameter $t=5/4$ gives 84 and leaves six arithmetic choices. The parameter $t=7/8$ gives 60 and also leaves six choices.

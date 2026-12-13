# Seven-key closure for average heap construction

**A finite, independently replayable research note.** This is a restricted optimality result, not a smaller unrestricted upper bound. The proof uses exact finite Bellman searches, not a simulation. No priority claim is made.

## Result and comparison model

Given a uniformly random permutation of distinct keys, count binary key comparisons needed to build a max-heap on a perfect tree of height $K$ (edges, $2^{K+1}-1$ keys). A *direction* at a parent orders its two children by key. A colored heap records the heap inequalities and any subset of those directions, with transitive consequences. **Exact** means that the comparisons made so far leave *all and only* the linear extensions of the displayed partial order. Bookkeeping is free; labels may be rearranged.

Fix a bottom-up traversal. Use the following class for $K\ge2$:

1. At each bottom height-two subtree, use **any** comparison tree on its seven unprocessed keys ending in an exact colored seven-key heap. Use no external keys.
2. At a higher merge of height $h\ge3$, set the incoming root key $x$ aside. As in McDiarmid–Reed (MR), follow larger children until selecting the root $r=y_{h-2}$ of a seven-key block. Ask for unknown directions only, and do not test $x$ during this prefix.
3. Allow **any** adaptive binary comparison tree confined to $x$ and the selected seven keys. Return the maximum of the eight and an exact colored heap on the other seven. Here exactness is local as well: the entire set of local orders at a terminal equals the full class of its output, not merely a subset admitting that output.
4. If $x<r$, shift $y_1,\ldots,y_{h-2}$ one edge up and insert the returned block. If $x>r$, finish the ordinary upward scan against $y_{h-3},\ldots,y_1$ and use the ordinary prefix shift. In the latter case $r$ is still the block root. Erase directions at prefix positions through which a winner moved up, retaining the others. Outside the selected block and prefix, change nothing.

Choices may use earlier transcripts and independent randomization. The input partition and traversal order are fixed. No comparisons are permitted between distinct unfinished blocks other than the specified prefix operations. In particular this does **not** cover policies carrying extra non-sibling relations, arbitrary changes of the upper search, or early cross-subtree tests.

**Theorem.** For every finite $K\ge2$, minimizing expected comparisons in this class gives the same optimum as restricting the initial seven-key builders to MR and the later bottom actions to ordinary MR or Long's delayed test. The reduction does not require a first-return estimate. Combining it with [Long, *Building binary heaps with fewer comparisons on average*, v1, Proposition 6](https://hexagonmath.org/pdf/2612.00774v1#page=9) gives, for $K\ge5$, an optimal rule in this wider class: delay just at eligible merges of height at least four. The latter height cutoff and its limiting numerical cost are applications of that preprint, **not** independently inferred from a few observed sizes or asserted for arbitrary heap builders.

For orientation, the ordinary colored-heap approach is from [McDiarmid and Reed, *Building heaps fast*, Journal of Algorithms 10 (1989), 352–365](https://cgm.cs.mcgill.ca/~breed/2016COMP610/BUILDINGHEAPSFAST.pdf). The new issue considered here is unrestricted local optimization of *both* the initial seven and the subsequent eight keys under exact colored closure, with the downstream value derived rather than chosen as a proxy.

## 1. The local experiment

In a perfect tree a sibling comparison at an unknown direction is conditionally fair. Indeed, conditional on the orders inside the two equal subtrees, their interleaving is uniform: both have the same external predecessors and no external successors. An ancestor's sibling relation involves the ancestor, not a comparison across these two subtrees. Thus specifying an additional direction halves the extension count.

Under MR, after all downward directions have been exposed, let $D$ be the number of path winners larger than $x$. The ordinary shift erases the first $D$ directions; the comparison poset is exactly that of the resulting heap with the others retained. To see the converse implication, the shifted winners become parents of their former siblings; the suffix winners still dominate their former siblings by their retained directions. The chain with $x$ inserted and every off-path inequality are then recovered. For fixed exposed directions the output for depth $d$ consequently has $2^d$ times the extensions of that for $d=0$. Hence

$$
 \Pr(D=d)=2^d/(2^{h+1}-1),\qquad 0\le d\le h .
$$

This law does not depend on the exposed directions. It can be used after *partial* exposure by averaging over the rest.

Let $g=1$ if $x>r$, and $g=0$ otherwise. On $g=1$ the internal order of the seven is uniform over its colored extensions, independent of the gap where $x$ falls in the upper chain: the group has only predecessors outside it, constraining its root. On $g=0$, the seven keys below $r$ (including $x$) have a uniform local extension law; each of the seven ranks for $x$ below $r$ is equally likely. In either case, external interleaving counts are identical across the possible internal orders for fixed exterior comparisons. Thus for **each** original local heap extension the weights on the seven lower ranks of $x$ are 1 each, and on its top rank the weight is

$$
 z=1-2^{-(h-2)},\qquad
 \Pr(g=1)=\Pr(D\le h-3)=\frac{2^{h-2}-1}{2^{h+1}-1}=\frac{z}{7+z}.
$$

The normalization per heap extension is $7+z$. The finite search below also covers the auxiliary endpoints $z=0,1$.

Exact local outputs reassemble into exact global ones: on $g=0$ the displaced $r$ now dominates the returned block and its former sibling, and on $g=1$ the output block is still headed by $r$. The ordinary prefix argument above applies outside the block. On either branch any comparison transcript internal to the block imposes no extra exterior relation. Conditional on $g$, the upper direction updates, the remaining prefix cost, and all other blocks are therefore independent of the particular local action and its answers. In particular we must allow **different** continuation prices on the two branches; a single multiplier of a next-insertion cost need not describe the right problem.

## 2. A three-price value for a seven-key block

Use three bits: whether the two children of the root are ordered, and whether the leaf pair under each child is ordered. With the top direction known put the stronger child first; otherwise sort the two bits. The seven resulting labels, in order, are

$$
 000,\ 001,\ 011,\ 100,\ 101,\ 110,\ 111.
$$

For $p,a,b\in[0,1]$ define the **credit** vector in this order by

$$
 R(p,a,b)=\big(0,(a+b)/2,a+b,p,p+b,p+a,p+a+b\big).
$$

Credit is subtracted from cost. The top direction is worth $p$. For a known stronger child, its leaf flag is worth $a$ and the other $b$; with no known stronger child, a single flag is worth the mean. These are not assumed physical prices. Section 4 proves that the exact cost-to-go belongs to this class of functions.

## 3. Two finite lemmas and why endpoints suffice

**Insertion lemma.** Fix the input color and arbitrary prices $(p_g,a_g,b_g)\in[0,1]^3$ on each branch $g$. For the local eight-key experiment, minimize comparisons minus output credit. An optimum is either ordinary MR or the following delay when the selected final leaf pair is unordered. Compare the two children of $r$ if necessary, call the stronger one $c$, and its two leaves $l,m$:

- If $x<l$, compare $l,m$ and finish the triple.
- Otherwise test $x$ against $c$. If $x<c$, test $x$ against $m$ and finish the triple.
- If $x>c$, compare $x,r$ and keep $l,m$ unordered.

Finishing the triple promotes $c$, uses the maximum of $x,l,m$ as the new cherry parent, and records the losers' order just when determined. MR instead exposes $l,m$ before testing $x$ against their maximum, then against $c,r$ as necessary. The verification checks the final comparison masks, not merely their sizes.

When eligible the immediate expected saving of delay is $z/(7+z)$. In fact $x>c$ has mass $(1+z)/(7+z)$ and saves one comparison; on $x<c$ the triple is exchangeable with six equiprobable orders and the conditional price is an extra $1/6$ comparison. On $x<c$ both tests leave the new top direction unknown and order the chosen bottom pair with probability $1/3$. On $x>c$ the new top direction points to the chosen child; delay alone loses the flag there. Thus the **net** saving, including future credits, is

$$
 \Delta=\frac{z-a_0-z a_1}{7+z}.
$$

When the selected leaves are already ordered both reference procedures use MR.

**Proof by exact computation.** Let $S$ be the remaining orders, $m(S)$ their total mass, and $S_{ij}$ those with $i>j$. For each allowed terminal take its negative total credit, and for each nontrivial comparison take

$$
 m(S)+V(S_{ij})+V(S\setminus S_{ij}).
$$

Take the minimum; an impossible state has infinite cost. This exhausts all deterministic trees, including strategies that continue past a legal terminal. Randomization cannot lower the minimum. There are 640 underlying orders. The program enumerates output labellings and all direction states and keeps a mask only where all $80/2^f$ extensions of its $f$-flag output occur. Every feasible terminal size is divisible by ten, hence either child failing that divisibility test excludes a comparison. Orders with zero endpoint weight must still be correctly handled. Integer scores use twice the objectives to avoid fractions.

For fixed policy the unnormalized objective is affine in

$$
 (z,p_0,a_0,b_0,zp_1,za_1,zb_1).
$$

On either side of $a_0+za_1=z$ the better reference is fixed. It suffices to test $z=0$ with 8 binary price triples, and $z=1$ with 64 pairs of binary triples. To see why, decompose every interior $z$ as a mixture of the two endpoints, giving the branch-one prices only at endpoint one. For $a_0+za_1\le z$ take $a_0(0)=0$, $a_0(1)=a_0/z$. On the opposite side take $a_0(1)=\min(1,a_0/z)$ and $a_0(0)=(a_0-z a_0(1))/(1-z)$. All prices remain in the unit interval, and the mixture stays on its original side. At endpoint one the diagonal divides the unit square into two triangles with binary corners, and the other coordinates are unrestricted intervals. At endpoint zero the reference is MR or a tie. Thus the endpoint inequalities hold throughout. The executable verifies all 504 initial-color checks using 7,859 shared masks.

**Seed lemma.** On seven initially unordered keys with the same terminal credit and no incoming key, building two triples by MR and then merging by MR minimizes the objective. The same recurrence, now on the transitive closure of the partial order modulo relabelling, proves this at the 8 binary price triples. Direct enumeration of all 5,040 inputs gives a total of 35,760 comparisons and the terminal histogram $(1920,1920,480,0,0,480,240)$. The DP considers 415 reachable states after divisibility pruning. For a fixed policy the objective is affine in the three prices, so vertex checks suffice. The script builds canonical row masks by trying all permutations within tied predecessor/successor counts; the extension count is the sum over choices of a minimal remaining element. These calculations do not assume a terminal after a fixed number of comparisons.

## 4. Why these prices suffice for the actual continuation

Induct backward over the traversal. At any stage, fix the externally visible configuration (positions, processed shapes, and directions strictly above bottom seven-key blocks), not the lower colors. Claim that the minimum expected remaining cost is a constant minus a sum of independent credits of the form in Section 2, one per completed block. Coefficients and the constant may depend on the exterior configuration. Distinct key identities have no effect by relabelling. The claim is trivial after the last merge.

An initial seven-key construction introduces a block with no exterior change depending on its color. Apply the seed lemma to absorb its value into the constant. At a higher merge, condition on all exposed upper directions. Such choices and their costs do not depend on the blocks' colors. For each $g$ the next exterior configuration has a distribution independent of the selected local policy, by Section 1. For the selected block take conditional means of its next credit coefficients at each $g$; this is valid because the upper rank gap, where needed, is conditionally independent of local orders. Every unselected block simply takes its conditional mean coefficients. Its term, like the expected exterior cost, is therefore fixed when optimizing the local action. The insertion lemma applies.

It remains to show that the **optimized** incoming value also has the required form. On this visit a known top direction saves one comparison. If the stronger child's pair was known, MR saves the corresponding comparison compared with MR on the unknown pair, yielding identical color transitions. The latter case may optimize by delay. Hence the selected pair's net credit is $1-\max(0,\Delta)$, in $[0,1]$. The unselected pair is unchanged. Its credit is the expectation of $b_g$ when the new top direction is known, or $(a_g+b_g)/2$ when unknown. Indeed, if the top direction is retained it points to the selected side, and whether it is retained is independent of either input flag and the two actions. This credit too belongs to $[0,1]$. If the original stronger side is unknown the two possibilities are conditionally fair, so one flag is worth the mean of these credits. This proves the asserted form before the visit with $p=1$. Averaging over prefix choices (including whether each block is selected) preserves the form by linearity. No estimate of how many times a pair may be revisited was used.

The optimal action can now always be taken to compare the two children if needed, then choose MR or delay before testing $x$, based only on available information. This is a feasible policy in the smaller class. Conversely all its policies lie in the specified enlarged class. The minima agree, as claimed.

## Reproduction and limitations

Run Python 3.10 or later, standard library only:

```sh
python verify_seed.py
python verify_insert.py
```

The output is recorded in [results.txt](results.txt). A change in set iteration order is irrelevant to the counts. The proof rests on the finite verification as well as the analytic induction. A policy storing relations other than the exact colored state, mixing across unfinished blocks, or comparing the outsider before this prefix finishes is **not** ruled out. No unrestricted asymptotic lower bound follows.


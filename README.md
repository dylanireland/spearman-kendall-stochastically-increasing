# A counterexample to the last conjecture of Hutchinson and Lai on Spearman's rho and Kendall's tau

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.10445](https://hexagonmath.org/2612.10445).

Spearman's rho and Kendall's tau are two standard numbers for the question how strongly one quantity goes up when
another one goes up. In 1990 T. P. Hutchinson and C. D. Lai conjectured three inequalities between them [1]. Two
were known to be false. The paper in this repository, [paper.tex](paper.tex), shows that the last one is false as
well.

## The question

Take pairs of measurements, for example height and weight, and pick two pairs at random. Kendall's tau is the
chance that the two pairs agree (the taller one is also heavier) minus the chance that they disagree. For
Spearman's rho one replaces every measurement by its rank and computes the ordinary correlation of the ranks. Both
numbers are 0 for independent quantities and 1 if the order is the same for both.

A pair of quantities is called stochastically increasing if it goes up together in a regular way: whenever one of
the two is larger, large values of the other one become more likely, at every level. Many of the usual models have
this property. The last open part of the conjecture said that then

    rho <= 2 tau - tau^2

P. Munroe, T. Ransford and C. Genest refuted another part in 2010 and wrote that this one remains to be proved or
disproved [2].

## The answer

It is false. Here is a small example. Put 60 units of mass on a square, according to this table:

| | 25 | 5 | 5 | 25 |
| --- | --- | --- | --- | --- |
| 25 | 20 | 4 | 1 | 0 |
| 5 | 4 | 0 | 0 | 1 |
| 5 | 1 | 0 | 0 | 4 |
| 25 | 0 | 1 | 4 | 20 |

The numbers at the edge are the sums of the rows and columns and also the widths of the cells, so that the side of
the square is 60. Inside each cell the mass is spread evenly.

- Tau. Two units in cells of the same row or column agree and disagree equally often. For the others count the
  products: 20*30 + 4*29 + 1*25 + 4*29 + 1*25 = 882 for the pairs that agree, 4*5 + 1*6 + 1*6 + 4*5 = 52 for the
  pairs that disagree. So tau = 2*(882 - 52)/60^2 = 83/180 = 0.46111.
- Rho. The centers of the four strips are 5/24, 11/24, 13/24 and 19/24 of the side. Mass times row center times
  column center, added up, is 10684/(60*24^2), and rho = 12*10684/(60*24^2) - 3 = 511/720 = 0.70972.
- 2 tau - tau^2 = 0.70960, which is smaller than rho.
- Regularity. In every row divide the sums from the left by the sum of the row: 0.80, 0.96, 1, 1, then 0.80, 0.80,
  0.80, 1, then 0.20, 0.20, 0.20, 1, then 0, 0.04, 0.20, 1. Going down a column these numbers never increase, and the
  table is symmetric.

The main example of the paper has only 3 rows, and other examples in the paper have a larger violation. The paper
also shows that the inequality fails for every tau from 0.993 on, and just below 1/2, 2/3, 3/4 and so on.

## What is true

If one of the two quantities is stochastically increasing in the other, then

    rho <= 3 tau - 2 tau^(3/2)

For tau = 1/2 this gives 0.793. The conjecture said 0.75, and without any assumption rho can be as large as 0.875.
The bound of the paper is not the best possible one for any tau between 0 and 1.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes less than half a minute. The last line has to
be CONFIRMED. The program computes tau and rho of the examples in [examples.json](examples.json) cell by cell, with
exact fractions, tests that they are stochastically increasing, and checks the formulas of the paper on many
tables.

    python3 second_check.py

This takes a few seconds, shares no code with the first program, and computes the same numbers from the
distribution function on a grid of equal squares. The proofs do not
use them. Only the statement about the largest table in examples.json rests on a computation.

## Earlier work

- T. P. Hutchinson and C. D. Lai [1] conjectured -1 + sqrt(1 + 3 tau) <= rho <= min(3 tau/2, 2 tau - tau^2).
- An exercise in the book of R. B. Nelsen [3] has an example with rho > 3 tau/2. P. Munroe, T. Ransford and C.
  Genest [2] refuted the lower bound.
- W. Hürlimann [4] treated extreme value distributions, and in a preprint of 2004 [5] was the first to doubt the
  bound 2 tau - tau^2, because of a numerical evaluation. The copula used there satisfies the bound, as the paper
  explains.
- M. Schreyer, R. Paulin and W. Trutschnig [6] found all values of tau and rho that are possible without any
  assumption.
- An anonymous preprint of 1 December 2026 [9] proved the two upper bounds for two order statistics of a sample. L.
  Eriksson proved the lower bound for them [7], and found all values of tau and rho that are possible for extreme
  value distributions [8]. Eriksson also has an example in which only one of the two variables is stochastically
  increasing in the other, and rho is larger than 2 tau - tau^2 [7]. For pairs that are stochastically increasing in
  both directions this question is left open there.

How the work was made is stated in the Acknowledgments of the paper.

## What stays open

What is the largest rho for given tau if the pair is stochastically increasing? If one writes 1 - rho >= c (1 - tau)^2,
the conjecture asked for c = 1. The paper proves this with c = 3/4 and shows that c = 0.9906 is too much.

1. T. P. Hutchinson and C. D. Lai, *Continuous Bivariate Distributions, Emphasising Applications*, Rumsby
   Scientific, Adelaide, 1990.
2. P. Munroe, T. Ransford and C. Genest, [Un contre-exemple à une conjecture de Hutchinson et
   Lai](https://doi.org/10.1016/j.crma.2010.01.026), *C. R. Math. Acad. Sci. Paris* 348 (2010), 305-310.
3. R. B. Nelsen, *An Introduction to Copulas*, Springer, 1999, Exercise 5.36.
4. W. Hürlimann, [Hutchinson-Lai's conjecture for bivariate extreme value
   copulas](https://doi.org/10.1016/S0167-7152(02)00349-8), *Statist. Probab. Lett.* 61 (2003), 191-198.
5. W. Hürlimann, [Properties and measures of dependence for the Archimax
   copula](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=3177546), preprint, 2004.
6. M. Schreyer, R. Paulin and W. Trutschnig, [On the exact region determined by Kendall's tau and Spearman's
   rho](https://arxiv.org/abs/1502.04620), *J. R. Stat. Soc. Ser. B* 79 (2017), 613-633.
7. L. Eriksson, [Rank concordance under total positivity](https://airr.science/papers/ARR-2026-35CQK8SY2H8S5V74/),
   preprint ARR-2026-35CQK8SY2H8S5V74, 21 December 2026.
8. L. Eriksson, [The rank region of bivariate extreme value
   copulas](https://airr.science/papers/ARR-2026-3M6MPJACXJ9Y9SA7/), preprint ARR-2026-3M6MPJACXJ9Y9SA7, 21 December
   2026.
9. Anonymous, [Rank concordance of order statistics and the enumeration of shifted
   strips](https://doi.org/10.5281/zenodo.24724638), preprint, Evidence Press, 1 December 2026.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.

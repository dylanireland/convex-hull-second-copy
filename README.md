# Regular polygons and the convex hull of two touching copies

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

<!-- paper: add the Hexagon link here -->

Cut the same polygon out of cardboard twice, put the two pieces on a table so that they touch, and pull a rubber band
around both. How much larger than one piece is the area inside the band?

This depends on how the pieces lie. There are three ways to make the second copy: shift the first one, turn it by 180
degrees, or flip it over a line. For each of them take the position with the largest band. The area inside, divided by
the area of one piece, is a number that belongs to the polygon.

A. G.Horváth and Z. Lángi asked in 2014 which polygon with m corners has the smallest number [1]. They proved that it is
the regular one for some small m, and they asked whether this is true for every m. The paper in this repository,
[paper.tex](paper.tex), answers most of this question.

## The answer

Is the regular polygon with m corners the best one?

| m | shifted copy | turned copy | flipped copy |
| :-: | :-: | :-: | :-: |
| 3, 4 | yes [1] | yes [1] | yes [1] |
| 5 | yes [1] | yes [1] | open |
| 6 | yes [3] | yes | open |
| 7, 8 | no [7] | no | no |
| 9 | no | no | no |
| 10, 14, 18, 22, ... | open | open | open |
| all other m from 11 on | no [7] | no | no |

For shifted copies this is an older problem in other words. The number of a polygon is then 1 + 2Q/A, where A is its area
and Q the area of the largest quadrilateral in it. The question how small Q/A can be for m corners is in a paper of
D. Ismailescu, M. J. Kim and E. Wang [3], who ascribe it to R. Fleischer and others (1992). There one also finds the answer
2/3 for hexagons, which is the entry "yes [3]" in the table. Y. Du and R. Ding [7] solved it for pentagons in 2008, and they
computed Q/A for all regular polygons. The entries "no [7]" follow quickly from their numbers: some regular polygon with
fewer corners is better, and one can cut off tiny corners to get exactly m of them. They did not say so. New for shifted
copies are the link between the two problems, the case m = 9, that a small change makes the regular polygon better if 4
divides m, and that no other hexagons are as good as the affine regular ones.

For m = 10, 14, 18, ... and the first two kinds of copies the regular polygon is the best one among all polygons that look
the same after a turn by 180 degrees. This follows from a theorem of Z. Lángi and S. Wang of 2025 [5]. The paper has
another proof, which also shows that no other polygon of this kind is as good, except for affine images. For the numbers
m that are divisible by 4 the answer no for the first two kinds of copies follows from the theorem in [5] as well.

## An example to check by hand

Take the octagon with the corners

    (9, 0)  (6, 6)  (0, 8)  (-6, 6)  (-9, 0)  (-6, -6)  (0, -8)  (6, -6)

Its area is 204. Put the second copy 18 units to the right. The two touch in the point (9, 0). This copy is a shifted one,
a turned one and a flipped one at the same time, because the octagon is symmetric. The band around both encloses the area
204 + 18 * 16 = 492, and

    492 / 204 = 2.4117...

For the regular octagon the largest band gives 1 + sqrt(2) = 2.4142... for all three kinds of copies. That no other
position of the second octagon gives more than 2.4117... is shown in Section 2 of the paper, in a few lines.

## Why this works

In a regular octagon the band is largest if the copy is moved exactly in the direction of a corner. Now pull two opposite
corners out a little, and push the two corners in the perpendicular direction in. The largest band does not get larger, but
the octagon does. So the quotient gets smaller. The same works whenever 4 divides m.

If m is odd, a regular polygon with one or three corners fewer is better in almost all cases, and one can cut off tiny
corners to get exactly m of them. For a few small m the paper uses other polygons. They are in
[polygons.json](polygons.json).

## Check it

    python3 verify.py

This needs Python 3.8 or later, no other packages and about 15 seconds. The last line has to be CONFIRMED. The program
lays the copies of every polygon in the file side by side, finds the hull and its area in fractions, without rounding, and
compares the result with the regular polygon. It also tests the lemmas of the paper on random polygons.

    python3 second_check.py

This shares no code with the first program and finds the hulls and the largest bands in another way. Both programs run on
GitHub after every change.

The flipped copies for m = 9, 13, 17, 21 and 25 are the only place where the proofs need a computer.

## Earlier work and open questions

- The three numbers are from [1]. For all convex shapes instead of polygons, ellipses are best for the first two kinds of
  copies and circles for the third one. For shifted and turned copies the bound is due to C. A. Rogers and G. C. Shephard [2].
  For shifted copies it also follows from a theorem of E. Sas on quadrilaterals in convex shapes [6].
- The theorem on hexagons uses that four corners of a convex hexagon span at least two thirds of its area. This was proved
  by D. Ismailescu, M. J. Kim and E. Wang [3], and for shifted copies it is the same statement as the "yes" in the table. The
  paper has another proof, which also shows when there is equality.
- The theorem for m = 10, 14, 18, ... is, apart from the question which polygons are equally good, a special case of a
  theorem of Z. Lángi and S. Wang [5] about normed planes, public since July 2025. The proof in the paper uses an
  inequality of M. Meyer and S. Reisner [4].
- The paper corrects a small slip in the value for m = 5 and turned copies. The right number is 3 - 1/sqrt(5) = 2.5527...
- Open: the cases that are marked in the table, and the exact smallest numbers for m = 7, 8 and 9.

How the work was made is stated in the Acknowledgments of the paper.

1. Á. G.Horváth and Z. Lángi, [On the volume of the convex hull of two convex bodies](https://arxiv.org/abs/1302.6164),
   *Monatshefte für Mathematik* 174 (2014), 219-229.
2. C. A. Rogers and G. C. Shephard, [Some extremal problems for convex bodies](https://doi.org/10.1112/S0025579300001418),
   *Mathematika* 5 (1958), 93-102.
3. D. Ismailescu, M. J. Kim and E. Wang, [On the maximum area of inscribed polygons](https://arxiv.org/abs/2104.12172),
   *Elemente der Mathematik* 76 (2021), 45-61.
4. M. Meyer and S. Reisner, [On the volume product of polygons](https://doi.org/10.1007/s12188-011-0054-3),
   *Abhandlungen aus dem Mathematischen Seminar der Universität Hamburg* 81 (2011), 93-100.
5. Z. Lángi and S. Wang, [Variants of a theorem of Macbeath in finite dimensional normed
   spaces](https://arxiv.org/abs/2507.11496), preprint, July 2025, Theorem 4.1 in version 1 and Theorem 5.1 in version 3.
6. E. Sas, [Über eine Extremumeigenschaft der Ellipsen](http://www.numdam.org/item/CM_1939__6__468_0/), *Compositio
   Mathematica* 6 (1939), 468-470.
7. Y. Du and R. Ding, [On maximum area polygons in a planar point set](https://doi.org/10.4171/EM/91), *Elemente der
   Mathematik* 63 (2008), 88-96, Theorem 1 and Lemma A.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.


<!-- README.md is generated from README.Rmd. Please edit that file -->

# pedplot

**pedplot** offers a fresh take on pedigree plotting in R. It produces
plots similar to **kinship2** and early versions of **pedtools**, but
with better alignments in many complex pedigrees and several novel
features. In particular, **pedplot** is designed for use by other
packages, simplifying downstream manipulation of plot elements. It was
developed for the [pedsuite](https://pedsuite.org/), but also works with
ordinary data frame input.

## Installation

Install **pedplot** with the command

``` r
install.packages("pedplot")
```

Alternatively, the development version is available from GitHub:

``` r
pak::pak("magnusdv/pedplot")
```

## Examples

The following examples illustrate some of the features of **pedplot**.
For convenience we use **pedtools** to create the pedigrees.

``` r
library(pedtools)
library(pedplot)
```

#### Fewer duplications

Complex pedigrees sometimes require duplicating individuals in the plot.
As such duplications tend to clutter the display, **pedplot** tries hard
to use as few as possible. The following example shows a half-sib mating
circle. Here **pedplot** needs only one repeated person, while
**pedtools** 2.12.1 uses four duplications.

``` r
x = halfSibCircular(g = 1)
plot(x, title = "pedtools 2.12.1")
plotPed(x, title = "pedplot")
```

<img src="man/figures/README-fewer-copies-1.png" alt="" width="100%" style="display: block; margin: auto;" />

#### Hidden founders

A novel feature of **pedplot** is the ability to hide selected founders.
This often simplifies the display of large pedigrees.

``` r
x = linearPed(2)
plotPed(x, title = "Full pedigree")
plotPed(x, hideFounders = c(2, 4), title = "Founders hidden")
```

<img src="man/figures/README-hidden-founders-1.png" alt="" width="100%" style="display: block; margin: auto;" />

#### Overriding symbol shapes

Sometimes it is useful to override the default symbol shapes for certain
pedigree members. For instance, diamond shapes are often used to mask
the sex of some individuals. In **pedtools** 2.12.0, only pedigree
leaves could be shown as diamonds, while **pedplot** allows overriding
the shapes for any individual.

``` r
x = nuclearPed()
plotPed(x, shape = c("diamond", "diamond", "triangle"))
```

<img src="man/figures/README-shapes-1.png" alt="" width="35%" style="display: block; margin: auto;" />

#### Exact sizes

Symbol sizes, padding (inner margin) and outer margins can be specified
exactly, in mm, cm or inches. Padding can also be specified in “symbol
sizes” (the width of a person symbol). Here are two examples:

``` r
plotPed(nuclearPed(), keep.par = TRUE,
        symbolsize = 1, symbolsizeUnit = "cm",
        margins = 2, marginsUnit = "cm")
box("plot", lty = 3); box("figure", col = "blue")

plotPed(nuclearPed(), keep.par = TRUE,
        padding = 1, paddingUnit = "sym",
        margins = 3, marginsUnit = "mm")
box("plot", lty = 3); box("figure", col = "blue")
```

<img src="man/figures/README-exact-size-1.png" alt="" width="100%" style="display: block; margin: auto;" />

#### Colours and annotations

Borders, hatch lines, fill colours and text can be controlled
independently.

``` r
plotPed(singleton(1), cex = 4, lwd = 10, hatched = 1, hatchDensity = 5, 
        hatchLwd = 3, col = "blue", fill = "green", hatchCol = "red",
        textAnnot = list(
          top = list("Mr X", cex = 2, col = "navy", font = 3, offset = 1),
          left = list("Age 42 ", cex = 1.5, col = "grey40"),
          right = list(" A/B", cex = 1.5, col = "darkred")))
```

<img src="man/figures/README-colours-1.png" alt="" width="50%" style="display: block; margin: auto;" />

#### Multiple pedigrees

A list of pedigrees can be plotted in one figure, with custom control of
the layout.

``` r
peds = list(nuclearPed(3), singleton(), nuclearPed(), cousinPed())
plotPed(peds, nrow = 2, gap = 0.7)
```

<img src="man/figures/README-multiple-1.png" alt="" width="80%" style="display: block; margin: auto;" />

See `?plotPed` for more options. For finer control, `alignPed()`,
`scalePed()`, `partsPed()` and `drawPed()` give access to the individual
plotting steps.

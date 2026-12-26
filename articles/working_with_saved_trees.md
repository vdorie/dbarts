# Working with dbarts Saved Trees

When a `dbarts` model is fit with the `keepTrees` option set to `TRUE`,
the sampler will return those trees in a “flat” format that corresponds
to a depth-first, left-hand traversal. Recursion can be used to map
functions over the nodes in this structure, aggregating statistics of
interest.

## Simulation

To illustrate, we generate a fake dataset according to the “Friedman 1”
model (Friedman 1991).

``` r

f <- function(x)
    10 * sin(pi * x[,1] * x[,2]) + 20 * (x[,3] - 0.5)^2 +
        10 * x[,4] + 5 * x[,5]

set.seed(99)
sigma <- 1.0
n     <- 100

x <- matrix(runif(n * 10), n, 10)
y <- rnorm(n, f(x), sigma)

data <- data.frame(x, y)
```

## Model Fitting

In order to interrogate the trees, they must be saved when the model is
fit. This is accomplished by setting:

- For `bartBT`: `keeptrees = TRUE`
- For `bart`: `keepTrees = TRUE`
- For a custom `dbartsSampler`,
  `control = dbartsControl(keepTrees = TRUE)`

In the context of our fake data, with small sample numbers for
illustrative purposes, a model can be fit thusly:

``` r

library(dbarts, quietly = TRUE)
```

    ## dbarts: 'bart' is the modern front door (formerly 'bart2'); 'bartBT' is the BayesTree-style one, with 0.9-x's argument names and defaults. A BayesTree-spelled 'bart' call is forwarded to 'bartBT' with a warning for this release.

``` r

bartFit <- bart(
    y ~ ., data,
    n.samples = 4,   # number of posterior samples
    n.burn = 1000,   # number of "warmup" samples to discard
    n.chains = 2,    # number of independent, parallel chains
    n.threads = 1,   # units of parallel execution
    n.trees = 3,     # number of trees per chain
    seed = 56,       # the first tree printed below has 7 nodes
    keepTrees = TRUE,
    verbose = FALSE)
```

## Extracting Trees

The extract function accepts as a `type` the value `"trees"`. If
present, the arguments `chainNums`, `sampleNums`, and/or `treeNums` can
be used to extract only a subset of trees, and `forest` selects among a
fit’s forests (a single index, a vector, or the default of every forest)
on a fit with more than one, such as a Bayesian causal forest or a
multinomial fit itself. On such a fit the `forest` column of the result
is a factor whose levels are the forests’ labels, in forest order
(`forest1`, `forest2` and so on for a forest with none), so that
`trees$forest == "z"` selects a forest and `as.integer(trees$forest)`
gives its position.

``` r

trees <- dbarts::extract(bartFit, "trees")

# the variable a node's `var` indexes, in order
variableNames <- colnames(dbarts::extract(bartFit, "varcount"))
```

## Flattened Trees

The `trees` data frame corresponds to a depth-first, left-hand-side tree
traversal.

``` r

print(head(trees, n = 10))
```

    ##    chain sample tree   n var       value
    ## 1      1      1    1 100   5  0.32695753
    ## 2      1      1    1  41  -1 -0.18257100
    ## 3      1      1    1  59   3  0.11890031
    ## 4      1      1    1   5  -1  0.15655510
    ## 5      1      1    1  54  -1 -0.10501127
    ## 6      1      1    2 100   1  0.27600326
    ## 7      1      1    2  27  -1 -0.13998059
    ## 8      1      1    2  73   2  0.33639681
    ## 9      1      1    2  17  -1 -0.03511857
    ## 10     1      1    2  56  -1  0.14612080

The columns refer to:

- `forest`, `chain`, `sample`, `tree` - index variables; `forest` is
  present only on a fit with more than one forest, so not on the
  single-forest fit above; `chain` is always present in
  `extract(type = "trees")`, 1 on a one-chain fit
- `n` - number of observations in node (from the training data, or from
  `newdata` when it is supplied; see “Counts for New Data” below)
- `var` - either the index of the variable used for splitting or -1 if
  the node is a leaf
- `value` - the cut point for an ordinal split (observations less than
  or equal to it go left); for an ordered-factor split, the last level
  that goes left counted from 1 plus a half, so `as.integer(x) <= value`
  replays it (see “Ordered Factors” below); `NA` for a categorical split
  (see “Categorical Splits” below); otherwise the leaf’s fitted value,
  which is its intercept under a linear leaf and `NA` under a
  Gaussian-process leaf (its fit is a function of the leaf’s covariates
  rather than a scalar - see `predict` for those)
- `directions` - present when the sampler has any categorical or
  ordered-factor predictor: for a categorical or ordered-factor split,
  one `"L"`/`"R"` character per level in level order, giving the branch
  that level is sent down; `NA` for ordinal splits and for leaves
- `missing` - present when any predictor has missing values: `"L"`/`"R"`
  giving the branch an `NA` on the split variable follows; `NA` where
  the rule has no missing values to route
- `beta.<column>` - one per covariate designated by a `linear` or `gp`
  leaf prior, holding that leaf’s coefficient; `NA` on internal nodes,
  absent entirely under the default constant leaf

The mapping between the values of `var` and the variable names is the
order of the columns of `extract(fit, "varcount")`, so
`colnames(extract(fit, "varcount"))[var]` names the variable a node
splits on, as seen below.

## Categorical Splits

A categorical predictor’s rule sends a subset of its levels down each
branch rather than cutting at a threshold, so it cannot be summarized by
a single cut point: `value` is `NA` for these rules, and the split
instead appears in `directions`.

``` r

set.seed(77)
n.cat <- 60
g <- factor(sample(letters[1:4], n.cat, replace = TRUE))
y.cat <- ifelse(g %in% c("a", "b"), 5, -5) + rnorm(n.cat, 0, 0.5)

catFit <- bart(y ~ g, data.frame(y = y.cat, g = g),
               n.trees = 3L, n.samples = 1L, n.burn = 20L, n.chains = 1L,
               n.threads = 1L, keepTrees = TRUE, seed = 0, verbose = FALSE)
catTrees <- dbarts::extract(catFit, "trees")
print(subset(catTrees, var != -1))
```

    ##   chain sample tree  n var value directions
    ## 1     1      1    1 60   1    NA       LLRR
    ## 4     1      1    2 60   1    NA       LLRL
    ## 7     1      1    3 60   1    NA       LLRL

`g`’s levels are `"a"`, `"b"`, `"c"`, `"d"`, in that order, so the first
tree’s `directions` of `"LLRR"` sends `a` and `b` left and `c` and `d`
right; `plotTree` labels the same rule with the levels its left branch
takes, `"g in {a,b}"`.

## Ordered Factors

An ordered factor is cut between its levels, so its split is read by
level name. `directions` has one `"L"`/`"R"` character per level, as it
does for an unordered factor, and `value` counts the levels from 1, as
`as.integer(x)` does: observations with `as.integer(x) <= value` go
left, and `levels(x)[floor(value)]` is the last level that goes left.
The sampler itself stores an ordered factor’s level codes and cut points
counting from 0, as `fit$data@cutPoints` shows, so `value` is one more
than the cut point stored there; `plotTree` labels the rule with the
level, as in `size <= medium`.

``` r

set.seed(78)
n.ord <- 80
size <- factor(sample(c("small", "medium", "large"), n.ord, replace = TRUE),
               levels = c("small", "medium", "large"), ordered = TRUE)
y.ord <- ifelse(size == "large", 5, -5) + rnorm(n.ord, 0, 0.5)

ordFit <- bart(y ~ size, data.frame(y = y.ord, size = size),
               n.trees = 3L, n.samples = 1L, n.burn = 20L, n.chains = 1L,
               n.threads = 1L, keepTrees = TRUE, seed = 0, verbose = FALSE)
ordTrees <- dbarts::extract(ordFit, "trees")
firstSplit <- subset(ordTrees, var != -1)[1L, ]
print(firstSplit)
```

    ##   chain sample tree  n var value directions
    ## 1     1      1    1 80   1   2.5        LLR

``` r

levels(size)[floor(firstSplit$value)]
```

    ## [1] "medium"

``` r

table(goesLeft = as.integer(size) <= firstSplit$value, size)
```

    ##         size
    ## goesLeft small medium large
    ##    FALSE     0      0    21
    ##    TRUE     32     27     0

## Tree Traversal

A useful technique for processing trees is
[recursion](https://en.wikipedia.org/wiki/Recursion_%28computer_science%29).
By having the function return the number of nodes it has processed, it
is possible to advance from the left-hand-side to the right by skipping
ahead the appropriate number of rows. For example:

``` r

# Turns a flattened tree data frame into a list of lists, or a "natural" tree
# structure.
rebuildTree <- function(tree, variableNames) {
    # A linear leaf's beta.<column> columns ride along automatically; a
    # constant leaf has none.
    slopeColumns <- names(tree)[startsWith(names(tree), "beta.")]

    # Define a worker function that will be recursively called on every node.
    rebuildTreeRecurse <- function(tree) {
        node <- list(
            value = tree$value[1],
            n     = tree$n[1]
        )
        # Check node if is a leaf, and if so return early.
        if (tree$var[1] == -1) {
            if (length(slopeColumns) > 0) {
                node$beta <- unlist(tree[1, slopeColumns])
            }
            node$n_nodes <- 1
            return(node)
        }

        node$var <- variableNames[tree$var[1]]

        # By removing the current row, we can recurse down the left branch.
        headOfLeftBranch <- tree[-1,]
        left <- rebuildTreeRecurse(headOfLeftBranch)
        n_nodes.left <- left$n_nodes
        left$n_nodes <- NULL
        node$left <- left

        # The right branch is obtained by advancing past the left nodes.
        headOfRightBranch <- tree[seq.int(2 + n_nodes.left, nrow(tree)),]
        right <- rebuildTreeRecurse(headOfRightBranch)
        n_nodes.right <- right$n_nodes
        right$n_nodes <- NULL
        node$right <- right

        node$n_nodes <- 1L + n_nodes.left + n_nodes.right

        return(node)
    }
    result <- rebuildTreeRecurse(tree)
    result$n_nodes <- NULL
    return(result)
}

treeOfInterest <- subset(trees, chain == 1 & sample == 3 & tree == 1)
print(rebuildTree(treeOfInterest, variableNames))
```

    ## $value
    ## [1] 0.3269575
    ## 
    ## $n
    ## [1] 100
    ## 
    ## $var
    ## [1] "X5"
    ## 
    ## $left
    ## $left$value
    ## [1] -0.2127236
    ## 
    ## $left$n
    ## [1] 41
    ## 
    ## 
    ## $right
    ## $right$value
    ## [1] 0.1189003
    ## 
    ## $right$n
    ## [1] 59
    ## 
    ## $right$var
    ## [1] "X3"
    ## 
    ## $right$left
    ## $right$left$value
    ## [1] 0.03025939
    ## 
    ## $right$left$n
    ## [1] 5
    ## 
    ## 
    ## $right$right
    ## $right$right$value
    ## [1] 0.191387
    ## 
    ## $right$right$n
    ## [1] 54
    ## 
    ## $right$right$var
    ## [1] "X10"
    ## 
    ## $right$right$left
    ## $right$right$left$value
    ## [1] -0.06387049
    ## 
    ## $right$right$left$n
    ## [1] 15
    ## 
    ## 
    ## $right$right$right
    ## $right$right$right$value
    ## [1] -0.1251306
    ## 
    ## $right$right$right$n
    ## [1] 39

Under a `linear` leaf prior, the same function attaches each leaf’s
slopes as `$beta`:

``` r

set.seed(21)
n.lin <- 60
x1.lin <- runif(n.lin); x2.lin <- runif(n.lin)
y.lin <- 3 * x1.lin + rnorm(n.lin, 0, 0.2)

linearFit <- dbarts(
    y.lin ~ x1.lin + x2.lin, data.frame(x1.lin, x2.lin, y.lin),
    leaf.prior = linear("x1.lin"),
    control = dbartsControl(n.chains = 1L, n.threads = 1L,
                            keepTrees = TRUE, n.samples = 2L, n.burn = 10L),
    n.trees = 3L)
invisible(linearFit$run())
linearTrees <- subset(linearFit$getTrees(), sample == 1 & tree == 1)
print(rebuildTree(linearTrees, c("x1.lin", "x2.lin")))
```

    ## $value
    ## [1] -0.04267711
    ## 
    ## $n
    ## [1] 60
    ## 
    ## $beta
    ## [1] 0.2236371

Using a `by` statement, it is possible to “rebuild” all trees at once:

``` r

allTrees <- by(
    data    = trees,
    INDICES = trees[,c("chain", "sample", "tree")],
    FUN     = rebuildTree, 
    variableNames = variableNames)

# One way to index the result of this:
#    allTrees[chain = "1", sample = "2", tree = "3"]
```

## Plotting Trees

`dbartsSampler` objects have a `plotTree` method that can be used to
visualize single trees:

``` r

bartFit$fit$plotTree(chainNum = 1, sampleNum = 3, treeNum = 1)
```

![](working_with_saved_trees_files/figure-html/plotTree-1.png)

## Getting Tree Predictions

The following function traverses a flattened tree, splits observations
while going down the branches, and populates a vector giving the
predicted value of that tree on input data. It requires data in the same
format as the fitted bart model so that it can evaluate the splits. As
written it assumes an ordinal split and a constant leaf; a categorical
split’s condition instead reads `directions`, and a column of an ordered
factor, which the sampler holds as level codes from 0 where `value`
counts from 1 ([`as.integer()`](https://rdrr.io/r/base/integer.html) of
the factor counts from 1), is named in `orderedColumns`, and a linear or
gp leaf’s fitted value depends on the leaf’s covariates rather than
being a single number - use `predict` for those.

``` r

getPredictionsForTree <- function(tree, x, orderedColumns = integer(0)) {
    predictions <- rep(NA_real_, nrow(x))
    
    getPredictionsForTreeRecursive <- function(tree, indices) {
        if (tree$var[1] == -1) {
            # Assigns in the calling environment by using <<-
            predictions[indices] <<- tree$value[1]
            return(1)
        }

        # an ordered factor's codes count from 0, its value from 1
        shift <- if (tree$var[1] %in% orderedColumns) 1 else 0
        goesLeft <- x[indices, tree$var[1]] + shift <= tree$value[1]
        headOfLeftBranch <- tree[-1,]
        n_nodes.left <- getPredictionsForTreeRecursive(
            headOfLeftBranch, indices[goesLeft])
        
        headOfRightBranch <- tree[seq.int(2 + n_nodes.left, nrow(tree)),]
        n_nodes.right <- getPredictionsForTreeRecursive(
            headOfRightBranch, indices[!goesLeft])
        
        return(1 + n_nodes.left + n_nodes.right)
    }

    getPredictionsForTreeRecursive(tree, seq_len(nrow(x)))

    return(predictions)
}

getPredictionsForTree(treeOfInterest, as.matrix(data[1:5, variableNames]))
```

    ## [1] -0.21272356 -0.06387049 -0.06387049 -0.21272356 -0.21272356

A `by` statement can be used to obtain all predictions for all trees.

## Counts for New Data

The recursion above routes new data through the trees by hand. To simply
count how a new dataset distributes across the (frozen) partition, pass
`newdata` to `extract`: the tree structure, split rules, and leaf
predictions are unchanged, and only the `n` column is recomputed by
routing that data through each tree. The predictors are supplied in the
same form as for `predict`.

``` r

newData <- data[1:5, ]
newTrees <- dbarts::extract(bartFit, "trees", newdata = newData, sampleNums = 3, treeNums = 1)
print(subset(newTrees, chain == 1))
```

    ##   chain sample tree n var       value
    ## 1     1      3    1 5   5  0.32695753
    ## 2     1      3    1 3  -1 -0.21272356
    ## 3     1      3    1 2   3  0.11890031
    ## 4     1      3    1 0  -1  0.03025939
    ## 5     1      3    1 2  10  0.19138698
    ## 6     1      3    1 2  -1 -0.06387049
    ## 7     1      3    1 0  -1 -0.12513059

## Advanced Traversal

The following function can be used to map an arbitrary function over a
tree.

``` r

mapOverNodes <- function(tree, f, ...) {
    mapOverNodesRecurse <- function(tree, depth, f, ...) {
        node <- list(
            value = tree$value[1],
            n = tree$n[1],
            depth = depth
        )
        if (tree$var[1] == -1) {
            node$n_nodes <- 1
            node$f.x <- f(node, ...)
            return(node)
        }
        node$var <- tree$var[1]
        node$f.x <- f(node, ...)
        
        headOfLeftBranch <- tree[-1,]
        left <- mapOverNodesRecurse(headOfLeftBranch, depth + 1, f, ...)
        n_nodes.left <- left$n_nodes
        left$n_nodes <- NULL
        node$left <- left

        
        headOfRightBranch <- tree[seq.int(2 + n_nodes.left, nrow(tree)),]
        right <- mapOverNodesRecurse(headOfRightBranch, depth + 1, f, ...)
        n_nodes.right <- right$n_nodes
        right$n_nodes <- NULL
        node$right <- right
        
        node$n_nodes <- 1 + n_nodes.left + n_nodes.right
        return(node)
    }
    result <- mapOverNodesRecurse(tree, 1, f, ...)
    result$n_nodes <- NULL
    return(result)
}
```

As an example of its usage, the following function aggregates all
ancestor/descendant relationships in a tree. In a data object - here an
R environment - it keeps track of the current state of traversal. This
includes the variables that have been used for splits above the current
node and also includes the current node’s depth, which is used to detect
backtracking.

``` r

observeInteractions <- function(node, ...) {
    if (is.null(node$var)) return(NULL)

    interactionData <- list(...)$interactionData
    # Make the current node visibile inside the environment.
    interactionData$node <- node
    with(interactionData, {
        if (node$depth <= currentDepth) {
            # If true, we have backtracked to go down the right branch, so we
            # remove the variables from the left branch.
            currentVariables <- currentVariables[seq_len(node$depth - 1)]
        }
        if (length(interactionData$currentVariables) > 0) {
            # This is a brute-force way of updating the following indices,
            # relying on the column-major storage order that R uses:
            #     hasInteraction[currentVariables,,drop = FALSE][,node$var]
            updateIndices <- currentVariables +
                (node$var - 1) * nrow(hasInteraction)
            hasInteraction[updateIndices] <- TRUE
        }
        currentVariables <- c(currentVariables, node$var)
        currentDepth <- node$depth
    })
    rm("node", envir = interactionData)
    
    # Since the function is used for its side effects, there isn't a return
    # value.
    return(NULL)
}

numVariables  <- length(variableNames)

# Define this as an environment as they are mutable
interactionData <- list2env(list(
    currentDepth = 0,
    currentVariables = integer(),
    hasInteraction = matrix(
        data = FALSE,
        ncol = numVariables, nrow = numVariables,
        dimnames = list(ancestor = variableNames, descendant = variableNames)
    )
))

invisible(mapOverNodes(
    treeOfInterest,
    observeInteractions,
    interactionData = interactionData
))
```

After execution, the boolean matrix in the interaction data environment
will contain all ancestor/descendant relationships in this tree.

``` r

print(interactionData$hasInteraction)
```

    ##         descendant
    ## ancestor    X1    X2    X3    X4    X5    X6    X7    X8    X9   X10
    ##      X1  FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE
    ##      X2  FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE
    ##      X3  FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE  TRUE
    ##      X4  FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE
    ##      X5  FALSE FALSE  TRUE FALSE FALSE FALSE FALSE FALSE FALSE  TRUE
    ##      X6  FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE
    ##      X7  FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE
    ##      X8  FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE
    ##      X9  FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE
    ##      X10 FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE

Finally, the entire process can be wrapped in a `by` statement and the
results aggregated across all trees in order to count the number of
times variables have specific relationships.

## References

Friedman, Jerome H. 1991. “Multivariate Adaptive Regression Splines.”
*The Annals of Statistics* 19 (1): 1–67.
<https://doi.org/10.1214/aos/1176347963>.

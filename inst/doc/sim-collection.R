## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(
  message = FALSE, warning = FALSE,
  fig.width = 7, fig.height = 4.5, fig.align = "center",
  dev = "png", dpi = 96
)
# spell out zero through nine in the prose
words <- function(n, cap = FALSE) {
  out <- as.character(n)
  small <- n %in% 0:9
  out[small] <- c("zero", "one", "two", "three", "four", "five", "six",
                  "seven", "eight", "nine")[n[small] + 1]
  if (cap) substr(out, 1, 1) <- toupper(substr(out, 1, 1))
  out
}
f2 <- function(x) sprintf("%.2f", x)
f3 <- function(x) sprintf("%.3f", x)

## ----load---------------------------------------------------------------------
library(dplR)
exampleRelease <- list(tree = 10, year = 1950, size = log(1.8),
                       decay = 25)
exampleEvent <- list(year = 1880, frac = 0.5, size = log(0.6), decay = 8)
sim <- sim.collection(seed = 1, release = exampleRelease,
                      event = exampleEvent)
sim

## ----parts, fig.height=8.5, echo=FALSE----------------------------------------
cores <- c("SIM06A", "SIM10A")
truthYears <- as.numeric(rownames(sim$truth$rwl))
phi <- sim$truth$params$phi

# the climate as the trees record it: through the tree's memory filter
climateFiltered <- as.numeric(stats::filter(sim$truth$climate$climate, phi,
                                            method = "recursive"))

coreParts <- lapply(cores, function(coreName) {
  width <- sim$truth$rwl[[coreName]]
  measured <- !is.na(width)
  list(name = coreName,
       measured = measured,
       age = sim$truth$age[[coreName]],
       noise = sim$truth$memory.noise[[coreName]] - climateFiltered,
       disturbance = sim$truth$disturbance[[coreName]],
       width = width)
})

# one y range per row, over the years each core was measured
rowRange <- function(part) {
  range(unlist(lapply(coreParts, function(cp) cp[[part]][cp$measured])))
}
ageRange <- rowRange("age")
widthRange <- rowRange("width")
logRange <- range(climateFiltered, rowRange("noise"), rowRange("disturbance"))

drawPanel <- function(cp, part, title, ylim, ylab, left) {
  plot(truthYears[cp$measured], cp[[part]][cp$measured], type = "l",
       xlim = range(truthYears), ylim = ylim, xlab = "", ylab = "",
       las = 1, yaxt = if (left) "s" else "n")
  if (part != "width" && part != "age") abline(h = 0, col = "grey75")
  mtext(title, side = 3, adj = 0, line = 0.2, cex = 0.75, font = 2)
  if (left) mtext(ylab, side = 2, line = 2.8, cex = 0.75)
}

oldPar <- par(mar = c(2, 1.5, 1.5, 0.5), oma = c(1, 3, 1.5, 0),
              mgp = c(2.5, 0.6, 0), cex.axis = 0.8)
# rows: age trend, climate (one panel), noise, disturbance, ring width
layout(matrix(c(1, 2,
                3, 3,
                4, 5,
                6, 7,
                8, 9), ncol = 2, byrow = TRUE))
for (k in 1:2) {
  drawPanel(coreParts[[k]], "age", "A, age trend", ageRange, "mm", k == 1)
  mtext(cores[k], side = 3, line = 1.3, font = 2)
}
plot(truthYears, climateFiltered, type = "l", ylim = logRange, xlab = "",
     ylab = "", las = 1)
abline(h = 0, col = "grey75")
mtext("C, climate through the tree's memory (both cores)", side = 3,
      adj = 0, line = 0.2, cex = 0.75, font = 2)
mtext("log", side = 2, line = 2.8, cex = 0.75)
for (k in 1:2) {
  drawPanel(coreParts[[k]], "noise", "T + E, noise through the memory",
            logRange, "log", k == 1)
}
for (k in 1:2) {
  drawPanel(coreParts[[k]], "disturbance", "D1 + D2, disturbance",
            logRange, "log", k == 1)
}
for (k in 1:2) {
  cp <- coreParts[[k]]
  drawPanel(cp, "width", "R, ring width", widthRange, "mm", k == 1)
  lines(truthYears[cp$measured], cp$age[cp$measured], lty = 2)
}
par(oldPar)

## ----rebuild------------------------------------------------------------------
rebuilt <- round(sim$truth$age * exp(sim$truth$memory.noise +
                                     sim$truth$disturbance), 3)
all.equal(as.matrix(rebuilt), as.matrix(sim$truth$rwl),
          check.attributes = FALSE)

## ----coll-values, include=FALSE-----------------------------------------------
params <- sim$truth$params
truthYrs <- as.numeric(rownames(sim$truth$rwl))
rwlYrs <- as.numeric(rownames(sim$rwl))

## ----seg, fig.height=7--------------------------------------------------------
seg.plot(sim$rwl)

## ----planted-table------------------------------------------------------------
simTruth <- sim$truth
nTree <- nrow(simTruth$pith)
planted <- data.frame(tree = simTruth$pith$tree,
                      pith = simTruth$pith$pith,
                      crowded = simTruth$pith$tree %in% simTruth$competition,
                      event = seq_len(nTree) %in% simTruth$event$trees,
                      release = seq_len(nTree) == simTruth$release$tree)
planted$error <- ""
errTree <- sim$ids[simTruth$errors$series, "tree"]
planted$error[errTree] <- paste(simTruth$errors$series, simTruth$errors$type,
                                simTruth$errors$year)
planted

## ----planted-values, include=FALSE--------------------------------------------
nStanding <- sum(simTruth$pith$pith < simTruth$event$year)

## ----match-years--------------------------------------------------------------
trueAge <- sim$truth$age[rownames(sim$rwl), ]
dim(trueAge)
dim(sim$rwl)

## ----truth-names--------------------------------------------------------------
names(sim$truth)

## ----agree--------------------------------------------------------------------
perfect <- as.rwi(exp(sim$truth$memory.noise[rownames(sim$rwl), ]))
rbind(pearson = rwi.stats(perfect, sim$ids, prewhiten = TRUE,
                          method = "pearson")[, c("rbar.wt", "rbar.bt")],
      spearman = rwi.stats(perfect, sim$ids,
                           prewhiten = TRUE)[, c("rbar.wt", "rbar.bt")])

## ----agree-many---------------------------------------------------------------
agree <- sapply(1:20, function(seed) {
  coll <- sim.collection(seed = seed, release = NULL, event = NULL,
                       errors = NULL)
  indices <- as.rwi(exp(coll$truth$memory.noise[rownames(coll$rwl), ]))
  pearsonStats <- rwi.stats(indices, coll$ids, prewhiten = TRUE,
                            method = "pearson")
  spearmanStats <- rwi.stats(indices, coll$ids, prewhiten = TRUE)
  c(pearson.wt = pearsonStats$rbar.wt, pearson.bt = pearsonStats$rbar.bt,
    spearman.wt = spearmanStats$rbar.wt, spearman.bt = spearmanStats$rbar.bt)
})
round(rowMeans(agree), 3)

## ----spearman-of, include=FALSE-----------------------------------------------
spearmanOf <- function(r) 6 / pi * asin(r / 2)

## ----sens---------------------------------------------------------------------
sensBt <- sapply(c(0, 0.3, 0.6), function(sensSdlog) {
  mean(sapply(1:20, function(seed) {
    coll <- sim.collection(seed = seed, sens.sdlog = sensSdlog, release = NULL,
                         event = NULL, errors = NULL)
    indices <- as.rwi(exp(coll$truth$memory.noise[rownames(coll$rwl), ]))
    rwi.stats(indices, coll$ids, prewhiten = TRUE, method = "pearson")$rbar.bt
  }))
})
setNames(round(sensBt, 3), c("sens.sdlog = 0", "0.3", "0.6"))

## ----slow-climate-------------------------------------------------------------
waveYears <- 1500:2025
wave <- setNames(0.15 * sin(2 * pi * (waveYears - 1500) / 150), waveYears)
baseline <- sim.collection(seed = 1, release = NULL, event = NULL,
                           errors = NULL)
withSlow <- sim.collection(seed = 1, release = NULL, event = NULL,
                           errors = NULL, climate.slow = wave)
fastClimate <- setNames(baseline$truth$climate$climate,
                        baseline$truth$climate$year)
waveInside <- sim.collection(seed = 1, release = NULL, event = NULL,
                             errors = NULL,
                             climate = fastClimate +
                               wave[names(fastClimate)])

## ----slow-climate-sizes, include=FALSE----------------------------------------
waveHere <- wave[names(fastClimate)]
shrink <- sd(waveInside$truth$climate$climate) / sd(fastClimate + waveHere)

## ----slow-rbar----------------------------------------------------------------
rbarThreeWays <- function(coll) {
  perfect <- as.rwi(exp(coll$truth$memory.noise[rownames(coll$rwl), ]))
  detrended <- detrend(coll$rwl, method = "Spline", nyrs = 30,
                       make.plot = FALSE)
  c(perfect = rwi.stats(perfect, coll$ids, prewhiten = FALSE,
                    method = "pearson")$rbar.bt,
    prewhitened = rwi.stats(perfect, coll$ids, prewhiten = TRUE,
                            method = "pearson")$rbar.bt,
    spline30 = rwi.stats(detrended, coll$ids, prewhiten = TRUE,
                         method = "pearson")$rbar.bt)
}
slowRbar <- sapply(1:10, function(seed) {
  base <- sim.collection(seed = seed, release = NULL, event = NULL,
                         errors = NULL)
  fast <- setNames(base$truth$climate$climate, base$truth$climate$year)
  slow <- sim.collection(seed = seed, release = NULL, event = NULL,
                         errors = NULL, climate.slow = wave)
  inside <- sim.collection(seed = seed, release = NULL, event = NULL,
                           errors = NULL,
                           climate = fast + wave[names(fast)])
  c(rbarThreeWays(base), rbarThreeWays(slow), rbarThreeWays(inside))
})
slowRbarTable <- matrix(rowMeans(slowRbar), nrow = 3, byrow = TRUE,
                        dimnames = list(c("no wave", "climate.slow",
                                          "wave in climate"),
                                        c("perfect", "prewhitened",
                                          "spline30")))
round(slowRbarTable, 3)

## ----noise--------------------------------------------------------------------
coreKurtosis <- function(collection) {
  logWidth <- log(as.matrix(collection$truth$rwl))
  coreA <- logWidth[, collection$ids$core == 1]
  coreB <- logWidth[, collection$ids$core == 2]
  coreDiff <- diff(coreA - coreB)
  excessKurtosis <- apply(coreDiff, 2, function(x) {
    x <- x[!is.na(x)]
    mean((x - mean(x))^4) / var(x)^2 - 3
  })
  median(excessKurtosis)
}
round(c(gaussian = coreKurtosis(sim.collection(seed = 1)),
        t6 = coreKurtosis(sim.collection(seed = 1, noise.df = 6)),
        t4 = coreKurtosis(sim.collection(seed = 1, noise.df = 4))), 2)

## ----age-shapes, fig.height=4-------------------------------------------------
openGrown <- sim.collection(seed = 1, compete = 0)
varied <- sim.collection(seed = 1, compete = 0, bai.trend = 0.3)
# each core's true age trend for its first 300 rings, by cambial age
byCambialAge <- function(collection) {
  ageTrend <- as.matrix(collection$truth$age)
  apply(ageTrend, 2, function(x) x[!is.na(x)][1:300])
}
oldPar <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 1), mgp = c(2.5, 0.7, 0))
matplot(byCambialAge(openGrown), type = "l", lty = 1, col = "grey30", log = "y",
        xlab = "Cambial age", ylab = "A (mm)", main = "bai.trend = 0")
matplot(byCambialAge(varied), type = "l", lty = 1, col = "grey30", log = "y",
        xlab = "Cambial age", ylab = "A (mm)", main = "bai.trend = 0.3")
par(oldPar)

## ----bai-age------------------------------------------------------------------
ageGrowthCor <- function(baiAge) {
  mean(sapply(1:20, function(seed) {
    coll <- sim.collection(seed = seed, bai.age = baiAge)
    treeAge <- coll$truth$params$end.year - coll$truth$pith$pith
    cor(log(coll$truth$growth$bai), treeAge)
  }))
}
round(c("bai.age = 0" = ageGrowthCor(0), "-0.5" = ageGrowthCor(-0.5)), 2)

## ----dead---------------------------------------------------------------------
withDead <- sim.collection(seed = 1, release = exampleRelease,
                     event = exampleEvent,
                     dead = list(frac = 0.3, span = 300))
withDead
range(as.numeric(rownames(withDead$rwl)))

## ----spread, fig.height=4-----------------------------------------------------
spreadOne <- sim.collection(seed = 1, release = NULL, event = NULL,
                            errors = NULL)
spreadHalf <- sim.collection(seed = 1, release = NULL, event = NULL,
                             errors = NULL, spread.b = 0.5)
logRatio <- function(collection, seriesName) {
  log(collection$truth$rwl[[seriesName]] /
        collection$truth$age[[seriesName]])
}
spreadYears <- as.numeric(rownames(spreadOne$truth$rwl))
ratioRange <- range(logRatio(spreadOne, "SIM01A"),
                    logRatio(spreadHalf, "SIM01A"), na.rm = TRUE)
oldPar <- par(mfrow = c(2, 1), mar = c(2, 4, 1.5, 1), mgp = c(2.5, 0.7, 0))
plot(spreadYears, logRatio(spreadOne, "SIM01A"), type = "l", las = 1,
     ylim = ratioRange, xlab = "", ylab = "log(R / A)",
     main = "SIM01A, spread.b = 1")
abline(h = 0, col = "grey75")
plot(spreadYears, logRatio(spreadHalf, "SIM01A"), type = "l", las = 1,
     ylim = ratioRange, xlab = "", ylab = "log(R / A)",
     main = "SIM01A, spread.b = 0.5")
abline(h = 0, col = "grey75")
par(oldPar)

## ----ramp, fig.height=3.5-----------------------------------------------------
ramped <- sim.collection(seed = 1, release = NULL, errors = NULL,
                         event = list(year = 1960, frac = 1,
                                      size = log(1.5), decay = 25,
                                      ramp = 4))
rampPulse <- ramped$truth$disturbance[["SIM10A"]]
rampYears <- as.numeric(rownames(ramped$truth$disturbance))
plot(rampYears, exp(rampPulse), type = "l", xlim = c(1940, 2025),
     xlab = "Year",
     ylab = "Growth multiplier", main = "An event that builds, SIM10A")

## ----real---------------------------------------------------------------------
data(wa082)
describe <- function(rwl, ids) {
  st <- summary(rwl)
  rs <- rwi.stats(detrend(rwl, method = "Spline", make.plot = FALSE), ids,
                  prewhiten = TRUE)
  c(series = ncol(rwl), trees = length(unique(ids$tree)),
    length = median(st$year), mean.mm = median(st$mean),
    sd.mm = median(st$stdev), ar1 = median(st$ar1),
    rbar.wt = rs$rbar.wt, rbar.bt = rs$rbar.bt, eps = rs$eps)
}
round(rbind(simulated = describe(sim$rwl, sim$ids),
            wa082 = describe(wa082, autoread.ids(wa082))), 3)

## ----lookAlike-real-----------------------------------------------------------
waStats <- describe(wa082, autoread.ids(wa082))
waLen <- summary(wa082)$year
lookAlike <- sim.collection(n.tree = 12, end.year = max(time(wa082)),
                       age.range = range(waLen) + 5,
                       rbar.bt = waStats[["rbar.bt"]],
                       rbar.wt = waStats[["rbar.wt"]],
                       release = NULL, event = NULL, errors = NULL,
                       site = "LIKE", seed = 1)
round(rbind(lookAlike = describe(lookAlike$rwl, lookAlike$ids),
            wa082 = waStats), 3)

## ----lookAlike-values, include=FALSE------------------------------------------
likeStats <- describe(lookAlike$rwl, lookAlike$ids)

## ----lookAlike-higher---------------------------------------------------------
lookAlikeHigher <- sim.collection(n.tree = 12, end.year = max(time(wa082)),
                                  age.range = range(waLen) + 5,
                                  rbar.bt = 0.43,
                                  rbar.wt = waStats[["rbar.wt"]],
                                  release = NULL, event = NULL,
                                  errors = NULL, site = "LIKE", seed = 1)
round(rbind(lookAlikeHigher = describe(lookAlikeHigher$rwl,
                                       lookAlikeHigher$ids),
            wa082 = waStats), 3)

## ----seeds--------------------------------------------------------------------
baseline <- sim.collection(seed = 1)
withSens <- sim.collection(seed = 1, sens.sdlog = 0.3)
identical(baseline$truth$climate, withSens$truth$climate)
withTNoise <- sim.collection(seed = 1, noise.df = 6)
identical(baseline$truth$climate, withTNoise$truth$climate)
identical(baseline$truth$competition, withTNoise$truth$competition)


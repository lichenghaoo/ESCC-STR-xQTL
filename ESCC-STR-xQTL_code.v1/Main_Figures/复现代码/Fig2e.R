# In the assembled Sankey panel the strata have fixed display heights.
# The eight mutually exclusive input counts determine the labels and widths of the connecting ribbons.
d <- read.csv("Fig2e_data.csv", check.names = FALSE)
mods <- c("eSTR", "aSTR", "sSTR", "mSTR")
present <- as.matrix(d[mods])
degree <- rowSums(present)
stopifnot(all(present %in% 0:1), all(d$eSTR == 1), all(d$Count > 0),
          !anyDuplicated(d$Combination), all(degree == d[["Affected phenotypes"]]))
colors <- c("#FFFFFF", "#E4E2ED", "#C5C3D7", "#A29EC1")

# Rectangle positions on the assembled figure, in points (origin at the top left).
rects <- list(
  eSTR = c(323.30, 394.03, 458.65, 498.64, 508.85),
  aSTR = c(323.30, 331.75, 344.31, 354.52),
  sSTR = c(323.33, 367.90, 406.76, 416.97),
  mSTR = c(322.29, 352.63, 383.18, 393.39)
)
left <- c(eSTR = 201.75, aSTR = 239.53, sSTR = 278.94, mSTR = 316.93)
right <- c(eSTR = 219.82, aSTR = 258.76, sSTR = 296.40, mSTR = 333.04)
nodes <- do.call(rbind, lapply(mods, function(mod) {
  degrees <- if (mod == "eSTR") 1:4 else 2:4
  bounds <- rects[[mod]]
  data.frame(mod = mod, degree = degrees, top = head(bounds, -1), bottom = tail(bounds, -1),
             count = vapply(degrees, function(k) sum(d$Count[present[, mod] == 1 & degree == k]), numeric(1)))
}))
paths <- lapply(which(degree >= 2), function(i) {
  active <- mods[present[i, ] == 1]
  data.frame(from = head(active, -1), to = tail(active, -1), degree = degree[i], count = d$Count[i])
})
edges <- aggregate(count ~ from + to + degree, do.call(rbind, paths), sum)

# Cubic control points record the manual ribbon routing of the published panel, in PDF points.
# layout_count is the source count at which that published ribbon width was measured.
curves <- read.table(header = TRUE, text = "
from to degree layout_count boundary x0 y0 x1 y1 x2 y2 x3 y3
eSTR mSTR 2 528 top 219.74 435.84 282.99 433.55 244.41 322.29 316.93 322.29
eSTR mSTR 2 528 bottom 219.82 458.57 284.23 443.52 244.41 352.49 316.93 352.49
eSTR sSTR 2 1013 top 219.80 401.06 269.89 401.06 234.08 324.35 278.97 323.37
eSTR sSTR 2 1013 bottom 219.73 435.84 261.89 431.84 247.03 362.33 278.94 367.90
eSTR aSTR 2 112 top 219.82 393.97 233.03 384.21 216.84 330.84 239.53 323.37
eSTR aSTR 2 112 bottom 219.80 401.06 238.70 394.13 213.74 337.37 239.53 331.75
aSTR mSTR 3 22 top 252.32 340.04 303.37 340.04 265.88 352.63 316.93 352.63
aSTR mSTR 3 22 bottom 252.10 344.31 303.15 344.31 265.80 357.78 316.85 357.78
aSTR sSTR 3 158 top 258.70 331.75 283.50 331.75 261.44 404.37 278.94 397.88
aSTR sSTR 3 158 bottom 258.75 340.09 283.56 340.09 254.13 406.76 278.94 406.76
sSTR mSTR 3 569 top 296.40 367.83 302.94 364.93 295.40 360.53 316.85 357.78
sSTR mSTR 3 569 bottom 296.40 395.75 306.66 395.75 302.76 386.15 316.93 383.21
sSTR mSTR 4 122 top 296.40 406.76 313.70 406.76 299.22 390.11 316.93 383.18
sSTR mSTR 4 122 bottom 296.40 416.97 319.73 407.24 302.74 393.56 316.93 393.56
eSTR aSTR 3 180 top 219.82 458.57 239.53 455.81 211.62 338.66 239.53 331.75
eSTR aSTR 3 180 bottom 219.74 469.64 245.13 469.64 214.00 344.31 239.39 344.31
eSTR sSTR 3 569 top 219.74 469.63 270.73 469.63 221.68 384.17 278.94 367.90
eSTR sSTR 3 569 bottom 219.82 498.49 270.82 498.49 250.94 391.67 278.94 397.88
aSTR sSTR 4 122 top 258.76 344.33 277.87 350.97 253.21 413.88 278.94 406.76
aSTR sSTR 4 122 bottom 258.76 354.67 273.52 361.52 255.45 411.81 278.94 416.97
eSTR aSTR 4 122 top 219.82 498.69 243.86 498.60 212.92 344.23 239.53 344.31
eSTR aSTR 4 122 bottom 219.82 508.70 246.49 508.82 217.42 354.82 239.53 354.52
", stringsAsFactors = FALSE)
key <- function(d) paste(d$from, d$to, d$degree)
flow <- match(key(curves), key(edges))
stopifnot(!anyNA(flow), setequal(key(curves), key(edges)))
curves$count <- edges$count[flow]

# Allocate each branch by its observed count, preserving the paper's original
# spacing and visual width scale for the corresponding stratum.
for (side in c("from", "to")) {
  endpoint <- if (side == "from") "y0" else "y3"
  for (ix in split(seq_len(nrow(curves)), interaction(curves[[side]], curves$degree, drop = TRUE))) {
    hi <- ix[curves$boundary[ix] == "top"]
    hi <- hi[order(curves[[endpoint]][hi])]
    lo <- ix[curves$boundary[ix] == "bottom"]
    lo <- lo[match(key(curves[hi, ]), key(curves[lo, ]))]
    old_width <- curves[[endpoint]][lo] - curves[[endpoint]][hi]
    width <- old_width * curves$count[hi] / curves$layout_count[hi]
    width <- width * sum(old_width) / sum(width)
    shift <- c(0, head(cumsum(width - old_width), -1))
    delta <- numeric(nrow(curves))
    delta[hi] <- shift
    delta[lo] <- shift + width - old_width
    near <- if (side == "from") c("y0", "y1") else c("y2", "y3")
    for (col in near) curves[[col]][ix] <- curves[[col]][ix] + delta[ix]
  }
}

dir.create("PDF", showWarnings = FALSE)
cairo_pdf("PDF/Fig2e.pdf", width = 149 / 72, height = 202 / 72, family = "Arial", pointsize = 10)
par(mar = rep(0, 4), xaxs = "i", yaxs = "i", xpd = NA)
plot.new()
plot.window(c(195, 344), c(511.5, 309.5))
t <- seq(0, 1, length.out = 90)
basis <- cbind((1-t)^3, 3*(1-t)^2*t, 3*(1-t)*t^2, t^3)
for (pair in unique(key(curves))) {
  pair_curves <- curves[key(curves) == pair, ]
  high <- pair_curves[pair_curves$boundary == "top", ]
  low <- pair_curves[pair_curves$boundary == "bottom", ]
  curve_xy <- function(row, axis) drop(basis %*% as.numeric(row[1, paste0(axis, 0:3)]))
  polygon(c(curve_xy(high, "x"), rev(curve_xy(low, "x"))),
          c(curve_xy(high, "y"), rev(curve_xy(low, "y"))),
          col = colors[high$degree], border = NA)
}
for (i in seq_len(nrow(nodes))) {
  n <- nodes[i, ]
  rect(left[n$mod], n$top, right[n$mod], n$bottom, col = colors[n$degree], lwd = 1)
  text(mean(c(left[n$mod], right[n$mod])), mean(c(n$top, n$bottom)), n$count, cex = 0.78)
}
text((left + right) / 2, 314.15, mods, cex = 0.91)
text(279.2, 445.7, "Affected", adj = c(0, 0.5), cex = 1)
text(279.2, 456.2, "phenotypes", adj = c(0, 0.5), cex = 1)
key_x <- c(282, 297.5, 313.8, 328.7)
rect(key_x - 3.5, 466.1, key_x + 3.5, 473.15, col = colors, lwd = 1)
text(key_x, 480.6, 1:4, cex = 0.82)
invisible(dev.off())

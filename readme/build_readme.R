# Run every R example in README.md, and refresh its figures and printed output.
# Usage, from the package root:  Rscript readme/build_readme.R
#
# HTML comments in README.md, placed before an R block, control what is done:
#   <!-- fig: name width height -->  save the plot as readme/figures/name.png,
#                                    and a dark version as name-dark.png
#   <!-- hide -->                    run the block without showing its output
#   <!-- skip -->                    do not run the block
# A text block preceded by <!-- output --> receives the output of the R block
# above it. Needs the png package, which makes the dark versions.

options(width = 80, digits = 5)
txt <- readLines("README.md", encoding = "UTF-8", warn = FALSE)
env <- new.env(parent = globalenv())
out <- character(0L)
last <- character(0L)
hero <- NULL
i <- 1L

open_png <- function(spec) {
  s <- strsplit(trimws(sub("-->", "", sub("<!-- fig:", "", spec))), " +")[[1L]]
  grDevices::png(file.path("readme", "figures", paste0(s[1L], ".png")),
                 width = as.numeric(s[2L]), height = as.numeric(s[3L]),
                 units = "in", res = 220, type = "cairo")
}

# Dark version: flip the lightness of each pixel, keep its hue, and place the
# result on the background color of GitHub in dark mode. Vivid colors that are
# already light are not darkened.
dark_png <- function(file) {
  a <- png::readPNG(file)[, , 1:3]
  hi <- pmax(a[, , 1], a[, , 2], a[, , 3])
  lo <- pmin(a[, , 1], a[, , 2], a[, , 3])
  vivid <- pmin(pmax((hi - lo - 0.25) / 0.2, 0), 1)
  shift <- (1 - hi - lo) * ifelse(hi + lo > 1, 1 - vivid, 1)
  bg <- grDevices::col2rgb("#0D1117") / 255
  fg <- grDevices::col2rgb("#F0F6FC") / 255
  for (k in 1:3) a[, , k] <- bg[k] + (a[, , k] + shift) * (fg[k] - bg[k])
  png::writePNG(pmin(pmax(a, 0), 1), sub("[.]png$", "-dark.png", file))
}

while (i <= length(txt)) {
  prev <- if (i > 1L) txt[i - 1L] else ""
  if (txt[i] == "```r") {
    end <- i + which(txt[-seq_len(i)] == "```")[1L]
    code <- txt[(i + 1L):(end - 1L)]
    if (!grepl("<!-- skip -->", prev, fixed = TRUE)) {
      is_fig <- startsWith(prev, "<!-- fig:")
      if (is_fig) open_png(prev) else grDevices::pdf(NULL)
      last <- utils::capture.output(
        source(textConnection(code), local = env, print.eval = TRUE)
      )
      grDevices::dev.off()
      cat("ok:", trimws(code[1L]), "\n")
    }
    out <- c(out, txt[i:end])
    i <- end + 1L
  } else if (txt[i] == "```text" && grepl("<!-- output -->", prev, fixed = TRUE)) {
    end <- i + which(txt[-seq_len(i)] == "```")[1L]
    out <- c(out, "```text", sub("[ \t]+$", "", last), "```")
    i <- end + 1L
  } else {
    if (startsWith(txt[i], "<!-- fig: hero")) hero <- txt[i]
    out <- c(out, txt[i])
    i <- i + 1L
  }
}

# The opening figure uses the soybean fit made further down
open_png(hero)
with(env, plot(subject_curves(soy, ids = c("1988P2", "1989F6", "1990F3")), ncol = 3))
grDevices::dev.off()

figs <- list.files("readme/figures", "[.]png$", full.names = TRUE)
for (f in figs[!grepl("-dark", figs)]) dark_png(f)

con <- file("README.md", open = "wb", encoding = "UTF-8")
writeLines(enc2utf8(out), con, useBytes = TRUE)
close(con)

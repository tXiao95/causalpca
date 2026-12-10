# Run from the project root. Annotate the slide's original vector figure.
fig_dir <- normalizePath("results/ATL-AA/percentile_contrasts")
original <- file.path(dirname(fig_dir), "arxiv_v1", "figures", "ers_causal_no_title_main_paper.pdf")
profiles <- read.csv(file.path(fig_dir, "percentile_profiles.csv"))
stopifnot(identical(profiles$percentile, c(10L, 25L, 75L, 90L)),
          all(is.finite(profiles$Z_slide)))

# Coordinates in PDF points, measured from the original figure's tick marks
# at Z = 0 and Z = 1. Z_slide already uses the positive PFOS orientation.
x <- 252.18 + (356.27 - 252.18) * profiles$Z_slide
stopifnot(all(x > 43.48 & x < 512.92))
work <- tempfile("atl-aa-figure-")
dir.create(work)
file.copy(original, file.path(work, "original.pdf"))
pdf(file.path(work, "marks.pdf"), width = 518/72, height = 4, bg = "transparent")
par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
plot.new()
plot.window(c(0, 518), c(0, 288))
segments(x, 32.33, x, 267, lty = "22", lwd = 0.9, col = "#4A515AB0")
# Place the two closest labels on opposite sides of their lines.
label_x <- x + c(0, 0, -5, 5)
text(label_x, 274, labels = paste0(profiles$percentile, "th"),
     cex = 0.76, col = "#454B52")
dev.off()

# Superimpose equal-size vector pages without rasterizing the original curve.
pdftex <- Sys.which("pdftex")
if (!nzchar(pdftex)) pdftex <- list.files(path.expand("~/.TinyTeX/bin"),
    "^pdftex$", recursive = TRUE, full.names = TRUE)[1]
stopifnot(file.exists(pdftex))
destination <- file.path(fig_dir, "ers_causal_percentile_profiles.pdf")
old_dir <- setwd(work)
writeLines(c("\\pdfpagewidth=518bp \\pdfpageheight=288bp",
             "\\pdfhorigin=0pt \\pdfvorigin=0pt",
             "\\pdfximage width 518bp height 288bp {original.pdf}\\edef\\base{\\the\\pdflastximage}",
             "\\pdfximage width 518bp height 288bp {marks.pdf}",
             "\\shipout\\hbox{\\rlap{\\pdfrefximage\\base}\\pdfrefximage\\pdflastximage}",
             "\\end"), "figure.tex")
status <- system2(pdftex, c("-halt-on-error", "-interaction=batchmode", "figure.tex"))
stopifnot(status == 0, file.copy("figure.pdf", destination, overwrite = TRUE))
setwd(old_dir)

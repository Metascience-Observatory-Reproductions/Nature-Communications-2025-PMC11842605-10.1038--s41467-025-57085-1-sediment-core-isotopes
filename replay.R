# Regenerate 134 isotope values of PMC11842605 in base R (same recipe as replay.py).
#   set.seed(123); u <- runif(79); d13C <- -29 + 3 * u; d15N <- 2 + 3 * u
# Run:  Rscript replay.R     (exits non-zero on any mismatch; compare.csv is written by replay.py)

d <- read.csv("PMC11842605-sediment-core-isotopes.csv", check.names = FALSE, stringsAsFactors = FALSE,
              encoding = "UTF-8")
colG <- "δ13Corg (‰, vs PDB)"
colH <- "δ15N (‰ vs air)"

# sheet row -> draw index (0-78), as in replay.py
posG <- c(`226`=0, `227`=1, `228`=2, `229`=3, `230`=4, `232`=6, `233`=7, `234`=8, `235`=9, `236`=10, `237`=11,
          `238`=12, `240`=14, `241`=15, `242`=16, `243`=17, `244`=18, `245`=19,
          `287`=20, `288`=21, `289`=22, `291`=23, `292`=24, `294`=26, `295`=27, `296`=28, `298`=30, `299`=31,
          `301`=33, `303`=35, `304`=36, `305`=37,
          `327`=39, `328`=40, `329`=41, `330`=42, `331`=43, `332`=44, `333`=45, `334`=46, `335`=47, `336`=48,
          `338`=50, `339`=51, `340`=52, `341`=53, `343`=55, `344`=56,
          `346`=58, `347`=59, `348`=60, `349`=61, `350`=62, `351`=63, `352`=64, `353`=65, `354`=66, `355`=67,
          `356`=68, `357`=69, `358`=70, `359`=71, `360`=72, `362`=74, `363`=75, `364`=76)
posH <- c(`226`=20, `227`=21, `228`=22, `229`=23, `230`=24, `232`=25, `233`=26, `234`=28, `235`=29, `236`=30,
          `237`=32, `238`=33, `240`=35, `241`=15, `242`=16, `243`=37, `244`=38, `245`=39,
          `286`=0, `287`=1, `288`=2, `289`=3, `290`=4, `291`=6, `292`=7, `294`=18, `295`=10, `296`=19,
          `298`=16, `299`=17, `301`=8, `303`=12, `304`=14, `305`=15,
          `327`=41, `328`=42, `329`=43, `330`=44, `331`=45, `332`=46, `333`=47, `334`=48, `335`=49, `336`=50,
          `338`=52, `339`=53, `340`=54, `341`=55, `343`=57, `344`=58,
          `346`=60, `347`=61, `348`=62, `349`=63, `350`=64, `351`=65, `352`=66, `353`=67, `354`=68, `355`=69,
          `356`=70, `357`=71, `358`=72, `359`=73, `360`=74, `362`=76, `363`=77, `364`=78)

set.seed(123)
u <- runif(79)

check <- function(col, pos, a) {
  rows <- as.integer(names(pos))
  pub <- as.numeric(d[[col]][match(rows, d$SheetRow)])
  gen <- a + 3 * u[pos + 1]
  # printed value = generated value rounded to 3 decimals (R rounds half to even; allow the half-way edge)
  ok <- !is.na(pub) & (abs(pub - round(gen, 3)) < 1e-9 | abs(abs(pub - gen) - 0.0005) < 1e-9)
  list(ok = sum(ok), n = length(rows))
}
g <- check(colG, posG, -29)
h <- check(colH, posH, 2)
cat(sprintf("d13C -29 + 3u: %d of %d claimed cells reproduced\n", g$ok, g$n))
cat(sprintf("d15N  2 + 3u: %d of %d claimed cells reproduced\n", h$ok, h$n))
cat(sprintf("\n%d of %d claimed values reproduced in R.\n", g$ok + h$ok, g$n + h$n))
quit(status = if (g$ok + h$ok == g$n + h$n) 0 else 1)

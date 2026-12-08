# Culture-origin figure with cultures stacked under their sequence.
#
# The culture_origin_w_miseqASVs figures put one culture per y-axis row, so with
# ~250 cultures over ~150 sequences almost every cell is empty and the figure is
# mostly whitespace. Here the y axis is just a stack position (1..n, hidden), so
# a sequence carrying twelve cultures gets twelve rows and one carrying a single
# culture gets one. Nothing is drawn where there is nothing to draw.
#
# Each tile carries its culture's name (bold where trait data exist) and, on a
# second line, how that culture was sequenced and resolved. Fill stays the
# source waterbody, so the separate resolution-method strip is not needed.

library(tidyverse)
library(ape)
library(ggtree)
library(patchwork)
library(ggtext)
library(ggnewscale)

# Project root: the Snakemake working directory when run from the workflow,
# or the enclosing git/RStudio project when sourced interactively.
proj <- here::here()
setwd(proj)

# ── Options ──────────────────────────────────────────────────────────────────
# Defaults reproduce the GTDB figures in results/plasmidsaurus. --taxonomy silva
# builds the SILVA-labelled set into its own directory. Parsed before the source
# chain below, because culture_metadata.R reads these as its configuration.
doc <- "Stacked culture-origin figures.

Usage:
  culture_origin_stacked.R [--taxonomy=<src>] [--clade-rule=<rule>] [--out-dir=<dir>] [--layout=<tsv>] [--placements=<tsv>] [--clades=<tsv>] [--clades-full=<tsv>] [--tip-ids] [--group-height=<h>] [--cyano-only]

Options:
  --taxonomy=<src>    taxonomy source for clade labels: gtdb, silva, or both
                      (both puts the SILVA and GTDB names on one column, two
                      lines, for direct comparison) [default: gtdb]
  --clade-rule=<rule> how a clade takes its name from its members: plurality
                      (commonest member taxon) or majority (strict majority,
                      else the shared genus) [default: plurality]
  --out-dir=<dir>     directory for the figures [default: results/plasmidsaurus]
  --layout=<tsv>      stacked layout table [default: results/cyano_tree_with_miseq/culture_stacked_layout.tsv]
  --placements=<tsv>  publication-figure placements [default: results/carol_group_tree/culture_placements_by_their_group.tsv]
  --clades=<tsv>      per-culture group membership, the short table meant to
                      be sent out, written only when given
  --clades-full=<tsv> the same rows with the figure-column keys and the joined
                      three-database labels, for code/culture_taxonomy_table.R
                      to join the per-rank lineages onto; written only when
                      given
  --tip-ids           print the clade/cluster id at each tree tip, so a column
                      can be matched to a row of the taxonomy table; always on
                      for --taxonomy both
  --group-height=<h>  cut the same tree again at this height, or at each of a
                      comma-separated list of heights, and draw a chip row over
                      the columns for each cut, so the effect of a looser cutoff
                      can be read off the figure we already have (0.03, 0.05,
                      and 0.10 ~ 97%, 95%, and 90% identity against the columns'
                      ~99%); the coarser cuts are drawn only, never used to
                      build a column
  --cyano-only        drop sequences a reference database positively places
                      outside the cyanobacteria
"
opts <- docopt::docopt(doc)
TAXONOMY_SOURCE <- opts[["--taxonomy"]]
CLADE_RULE      <- opts[["--clade-rule"]]
FIG_DIR         <- opts[["--out-dir"]]
LAYOUT_TSV      <- opts[["--layout"]]
PLACEMENTS_TSV  <- opts[["--placements"]]
CLADES_TSV      <- if (is.null(opts[["--clades"]])) NA_character_ else opts[["--clades"]]
CLADES_FULL_TSV <- if (is.null(opts[["--clades-full"]])) {
                     NA_character_
                   } else {
                     opts[["--clades-full"]]
                   }
TIP_IDS         <- isTRUE(opts[["--tip-ids"]]) || TAXONOMY_SOURCE == "both"
CYANO_ONLY      <- isTRUE(opts[["--cyano-only"]])
GROUP_HEIGHTS   <- if (is.null(opts[["--group-height"]])) {
                     numeric(0)
                   } else {
                     sort(as.numeric(str_split_1(opts[["--group-height"]], ",")))
                   }
stopifnot(!any(is.na(GROUP_HEIGHTS)))
stopifnot(TAXONOMY_SOURCE %in% c("gtdb", "silva", "both"),
          CLADE_RULE %in% c("plurality", "majority"))
# clade_consensus_label reads a vector of single taxa, so it cannot vote on
# pairs; dual labels need the per-database plurality below.
if (TAXONOMY_SOURCE == "both" && CLADE_RULE == "majority") {
  stop("--taxonomy both requires --clade-rule plurality")
}

# A SILVA run that kept any default path would overwrite the GTDB figures or
# their tables. Refuse rather than clobber.
if (TAXONOMY_SOURCE != "gtdb" &&
    (FIG_DIR == "results/plasmidsaurus" ||
     LAYOUT_TSV == "results/cyano_tree_with_miseq/culture_stacked_layout.tsv" ||
     PLACEMENTS_TSV == "results/carol_group_tree/culture_placements_by_their_group.tsv")) {
  stop("--taxonomy silva/both requires --out-dir, --layout and --placements pointed away from the GTDB outputs")
}
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

source("code/miseq_tree_placements.R")


# Strains Anya worked with, highlighted in one variant of the clade figure.
# "02WE242B" is spelled 2WE242B in the data (no leading zero) and is excluded
# regardless: it yielded 0 cyanobacterial reads, so it has no sequence to sit on
# and appears in no version of this figure.
anya_strains <- c("09WE387", "12WE349", "02WE397", "09WE389", "2WE242B",
                  "04WE368", "04WE370", "04WE371", "04WE373", "09WE377",
                  "09WE379", "09WE383")

# MiSeq tips are not in cluster_labels, so genus comes from the label itself.
genus_levels_all <- levels(cluster_labels$cluster_genus)
genus_of_label <- function(x) {
  g <- genus_word(x)
  factor(if_else(g %in% genus_levels_all, g, "Other"), levels = genus_levels_all)
}

# ── Stack the cultures under each sequence ───────────────────────────────────
# Within a stack: lakes stay together so the fill colours group rather than
# interleave, lakes are ordered by how many trait-measured cultures they
# contribute to THAT stack, and within a lake the trait-measured cultures come
# first. Net effect is that the cultures with trait data sit at the top of each
# column, which is where the eye lands.
stacked <- plot_df |>
  distinct(culture_name, tile_name, isolate_name, duplicate_of, tip_label,
           plot_order, lake, site_label, sampling_month, traits, in_analysis,
           traits_ch2, in_analysis_ch2, traits_any, method_short) |>
  left_join(culture_composition |> select(culture_name, mixture), by = "culture_name") |>
  # Cultures that yielded no cyanobacterial ASVs at all are not "clean", they
  # were never assessable; fold them in with the shallow ones.
  mutate(mixture = replace_na(mixture, "insufficient evidence")) |>
  group_by(tip_label, site_label) |>
  mutate(site_traits = sum(traits_any)) |>
  ungroup() |>
  # stack_row 1 is drawn at the top (the y scale is reversed). Grouped and
  # ordered by site_label rather than lake so the stacking order matches the
  # legend; site_label is a factor in the collaborator's stated order.
  arrange(plot_order, desc(site_traits), site_label, desc(traits_any), culture_name) |>
  group_by(tip_label) |>
  mutate(stack_row = row_number()) |>
  ungroup()

# Markdown per tile: bold name where traits were measured, method beneath it.
# geom_richtext keeps both lines in one label so their spacing scales with the
# text rather than needing hand-tuned nudge offsets in data units.
# Cultures with trait data are set bold AND larger, since bold alone at this
# size was too subtle to pick out.
stacked <- stacked |>
  mutate(tile_label = str_c(
    if_else(traits_any,
            str_c("<span style='font-size:6pt'>**", tile_name, "**</span>"),
            str_c("<span style='font-size:4.2pt'>", tile_name, "</span>")),
    "<br><span style='font-size:3.6pt;color:#404040'>", method_short, "</span>"
  ))

# ── Non-cyanobacteria ────────────────────────────────────────────────────────
# Dropped here, before the tree is pruned, so the sequence disappears from the
# tree panel as well as from the tiles rather than leaving a labelled branch
# with no column under it. A MiSeq ASV tip carries no cluster id and is never
# dropped: that set was already filtered to cyanobacteria upstream.
if (CYANO_ONLY && length(NONCYANO_CLUSTERS)) {
  drop <- stacked |>
    mutate(cid = as.integer(str_extract(tip_label, "(?<=\\[c)\\d+"))) |>
    filter(!is.na(cid), cid %in% NONCYANO_CLUSTERS)
  if (nrow(drop)) {
    cat(sprintf("--cyano-only: dropping %d culture(s) on %d sequence(s): %s\n",
                n_distinct(drop$culture_name), n_distinct(drop$tip_label),
                paste(sort(unique(drop$culture_name)), collapse = ", ")))
    drop |> distinct(tip_label) |>
      pwalk(\(tip_label) cat(sprintf("  %s\n", tip_label)))
    stacked <- stacked |> filter(!tip_label %in% drop$tip_label)
  }
}

# Counted here rather than before the filter above: these are the numbers the
# figures draw and the manuscript quotes, and under --cyano-only the two differ.
n_tips    <- n_distinct(stacked$tip_label)
max_stack <- max(stacked$stack_row)

cat(sprintf("%d cultures over %d sequences; deepest stack %d\n",
            n_distinct(stacked$culture_name), n_tips, max_stack))
cat(sprintf("median cultures per sequence: %.0f\n",
            median(count(stacked, tip_label)$n)))

# ── Tree, pruned to the sequences that actually carry cultures ───────────────
tr <- keep.tip(combined_tree, unique(stacked$tip_label))
capped <- cap_branch_lengths(tr)


# Two versions of the tree panel. The cladogram aligns every tip flush against
# the tiles; the branch-length version keeps real distances but leaves tips at
# very different depths, since the tree is dominated by one long branch. The
# column labels carry the tip-to-column matching either way.
make_tree_panel <- function(cladogram, capped) {
  # No tip points and no genus legend: the genus is written out in the column
  # label under every tip, so a coloured dot and a key covering every genus in
  # the study only repeat it, and the key takes the width that makes the column
  # labels legible.
  p <- ggtree(capped$tree,
              branch.length = if (cladogram) "none" else "branch.length") +
    layout_dendrogram() +
    theme_tree() +
    theme(axis.text.x = element_blank(), axis.text.y = element_blank())

  # The id sits between the tip point and the column it belongs to, which is the
  # only place it can be read against both the branch and the label. Nudged by a
  # share of the tree's own depth so it lands the same way on every figure,
  # whatever the scale. layout_dendrogram puts tips at x = 0 and the root at
  # -depth, so a positive nudge moves towards the tiles.
  #
  # Sized to be read, not merely present: the id is the only thing that tells
  # two columns carrying the same name apart, so it has to be legible at the
  # size the figure is actually looked at. Drawn with a white halo because the
  # gap below the tips is where sister branches run, and a bare number landing
  # on a branch line is unreadable; shadowtext draws the halo, with a plain
  # geom_text fallback so the figures still build without it.
  if (TIP_IDS && TIP_IDS_HERE) {
    depth <- max(node.depth.edgelength(capped$tree))
    nudge <- if (cladogram) 0.6 else depth * 0.05
    # The tip rows are taken from the plot ggtree has already built rather than
    # through aes(subset = isTip), so the layer is an ordinary geom and the halo
    # geom can be swapped in without going through geom_text2.
    tips <- subset(p$data, isTip)
    tips$tag <- tip_tag(tips$label)
    id_geom <- if (requireNamespace("shadowtext", quietly = TRUE)) {
      purrr::partial(shadowtext::geom_shadowtext, bg.colour = "white", bg.r = 0.15)
    } else {
      ggplot2::geom_text
    }
    # Horizontal, unlike the column labels: an id is one to five characters, so
    # it fits across a 0.45 in column without rotating, and a number read left
    # to right is what anyone will try to read first.
    p <- p + id_geom(data = tips, aes(x = x + nudge, y = y, label = tag),
                     angle = 0, hjust = 0.5, vjust = 0.5, size = TIP_ID_SIZE,
                     colour = "grey15", inherit.aes = FALSE, show.legend = FALSE)
  }

  # Weak nodes, for Reviewer 2. Only the ones below SUPPORT_MAX are labelled:
  # the question is which nodes are poorly supported, and a tree panel this
  # short cannot hold a number on all 40 nodes legibly. The halo is the same
  # trick the tip ids use -- the gap around a node is where sister branches
  # run, and a bare number on a branch line is unreadable.
  if (!is.null(TREE_SUPPORT) && nrow(TREE_SUPPORT)) {
    weak <- subset(p$data, !isTip) |>
      inner_join(filter(TREE_SUPPORT, ufboot < SUPPORT_MAX), by = "node")
    if (nrow(weak)) {
      sup_geom <- if (requireNamespace("shadowtext", quietly = TRUE)) {
        purrr::partial(shadowtext::geom_shadowtext, bg.colour = "white",
                       bg.r = 0.2)
      } else {
        ggplot2::geom_text
      }
      p <- p + sup_geom(data = weak, aes(x = x, y = y, label = ufboot),
                        angle = 0, hjust = 0.5, vjust = -0.45, size = 1.8,
                        colour = "#B2182B", fontface = "bold",
                        inherit.aes = FALSE, show.legend = FALSE)
    }
  }

  # Truncation only means anything on the distance-scaled version.
  if (!cladogram) {
    p <- p + geom_point2(aes(subset = node %in% capped$capped_nodes),
                         shape = 124, color = "red", size = 1)
  }
  p
}

# ── Tiles ────────────────────────────────────────────────────────────────────
# Each column is named above its tiles with the sequence's genus and species,
# which ties a column to a branch by reading rather than by tracing a line. The
# cluster id suffix is dropped; it is in culture_stacked_layout.tsv if needed.
# Rotated because a column is only ~0.45 in wide.
column_labels <- stacked |>
  distinct(tip_label, plot_order) |>
  mutate(genus = genus_of_label(tip_label),
         taxon = dual_render(str_squish(str_remove(tip_label, "\\s*\\[[^]]+\\]$"))))

# ── Coarser cuts, drawn over the columns ─────────────────────────────────────
# A chip row says which of this figure's columns a looser cutoff would merge,
# so the coarser clustering is read off the figure we already have rather than
# off a second figure that would have to be held beside it. Columns with no
# chip stay separate at that cutoff.
#
# BAND_ROWS is set before each call to save_stacked, because what counts as a
# coarser cut depends on what a column is. On the per-sequence figures a column
# is one sequence, so both the ~99% clades and the ~97% groups over them are
# coarser; on the clade figures a column is already a ~99% clade and only the
# ~97% groups are. Each entry is a named vector keyed by the figure's column
# label, plus the letter its ids are printed with.
BAND_ROWS <- list()

# Whether the tree panel numbers its tips, set per figure for the same reason
# BAND_ROWS is. On the per-sequence figures the number is the only thing that
# names a tip. On the clade figures the chip row directly under the labels is
# one box per column carrying the same id, so numbering the tips as well says
# it twice and puts the second copy where sister branches run.
TIP_IDS_HERE <- TRUE

# One chip per run of adjacent columns, not one per group, and each carries its
# id. A group is usually contiguous in tree order but is not guaranteed to be --
# the column order is the tree's, the grouping is the hclust's, and g22 is split
# by a column that is not in it -- so a single min-to-max bar would bracket
# columns that do not belong, and a bare bar could not say that two separated
# runs are one group.
#
# complete = TRUE keeps the groups that take in only one column, so the row
# covers every column and reads as a map of the cut: each column can be named
# by its group whether or not that group merged anything. complete = FALSE
# keeps only the groups that merge, so the row reads as a list of changes.
band_runs <- function(lv, map, complete) {
  if (is.null(map)) return(NULL)
  d <- tibble(tip_label = as.character(lv), idx = seq_along(lv)) |>
    mutate(grp = unname(map[tip_label])) |>
    filter(!is.na(grp)) |>
    group_by(grp) |>
    filter(complete | n() > 1) |>
    mutate(run = cumsum(c(TRUE, diff(idx) != 1))) |>
    group_by(grp, run) |>
    summarise(x = min(idx), xend = max(idx), .groups = "drop")
  if (!nrow(d)) NULL else d
}

# Rows that have something to draw on this figure, finest first. A row with
# nothing to draw is dropped rather than left blank, so the CarolGroups figures
# -- whose columns are the collaborator's groups and match no cut of our tree --
# are laid out exactly as they were before any of this existed.
#
# A complete row covers every column by design, so it keeps a chip even where a
# finer row drew the same span: punching holes in it wherever the two cuts
# happened to agree would stop it being a map of the cut, which is the whole
# reason for drawing it. A row of changes (complete = FALSE) drops those, since
# there it would be saying nothing the finer row had not.
band_rows <- function(lv) {
  rows <- list()
  seen <- tibble(x = integer(), xend = integer())
  for (r in BAND_ROWS) {
    runs <- band_runs(lv, r$map, r$complete)
    if (is.null(runs)) next
    if (!r$complete) runs <- anti_join(runs, seen, by = c("x", "xend"))
    if (!nrow(runs)) next
    rows[[length(rows) + 1]] <- list(runs = runs, prefix = r$prefix,
                                     complete = r$complete,
                                     fill = r$fill, ink = r$ink)
    seen <- bind_rows(seen, runs |> select(x, xend))
  }
  rows
}

# Row 1 sits directly over the tiles and later rows above it, each 0.28 of a
# tile row deep. Extents are in data units rather than line widths so the gap
# between the top tile edge (y = 0.5) and the column labels holds whatever size
# the figure is saved at.
# Dark for the tighter cut, light for the looser one, so a chip says which
# cutoff it belongs to before you read its letter. The ink follows the fill.
BAND_FILL_99 <- "grey25";  BAND_INK_99 <- "white"
BAND_FILL_97 <- "grey80";  BAND_INK_97 <- "grey15"

# With more than one coarser cut drawn the shade also has to say how coarse,
# so the cuts take a ramp that keeps darker = tighter: the ~97% row is the
# grey80 it has always been and each looser row above it is a step lighter.
# Indexed by position in COARSE, which is sorted finest first.
BAND_FILL_COARSE <- c("grey80", "grey87", "grey92", "grey95")
BAND_INK_COARSE  <- c("grey15", "grey15", "grey25", "grey25")

# The letter each cut's ids are printed with, one table for every cut drawn
# including the ~99% clades. The letters run in the order the cuts do, so the
# alphabet itself says how coarse a row is: a is the tightest and d the
# loosest. A cut at a height not in the table falls back to the next letter
# along, which keeps an experimental --group-height from colliding with these.
CUT_LETTERS <- c("0.01" = "a", "0.03" = "b", "0.05" = "c", "0.10" = "d")

cut_letter <- function(h) {
  key <- sprintf("%.2f", h)
  if (key %in% names(CUT_LETTERS)) unname(CUT_LETTERS[[key]])
  else letters[length(CUT_LETTERS) + match(h, setdiff(GROUP_HEIGHTS, as.numeric(names(CUT_LETTERS))))]
}

# The prefix a chip id is PRINTED with, which is no longer the letter above.
# The letter still tags the clade label, because that bracket doubles as the
# figure column key the per-sequence tables join on, but a chip now names the
# identity it was cut at: the manuscript calls a ~97% group c97_4, and the
# membership table's columns are group_a_99, group_b_97, group_c_95, and
# group_d_90, so a chip read off a figure can be found in the table and in the
# text without a key. Derived from the height rather than tabulated, so an
# experimental --group-height labels itself correctly (0.02 -> "c98_").
cut_prefix <- function(h) sprintf("c%g_", round(100 * (1 - h)))


# ── Isolate count per column ─────────────────────────────────────────────────
# Reviewer 2 asked for the number of isolates in each column. Drawn as the
# innermost row of the band stack rather than as a new layer of its own, so the
# chips and the rotated column labels above it are pushed up by the existing
# spacing arithmetic and nothing has to be re-tuned by hand.
#
# It is a transparent row -- the number alone, no box -- because a filled chip
# would read as another clustering cut, which is what every other row is.
#
# The count is of the isolates the FIGURE DRAWS, not of the column's membership
# in the tree: on a traits-only figure a kept-but-empty column correctly reads
# 0, which is the thing those blank columns exist to show.
COUNT_ROW <- TRUE

count_row <- function(stacked, lv) {
  if (!COUNT_ROW) return(NULL)
  n <- as.integer(table(factor(as.character(stacked$tip_label), levels = lv)))
  # The leftmost number says what the row is, so the row needs no key and no
  # caption. Every other column is the bare count.
  lab <- as.character(n)
  lab[1] <- str_c("n = ", lab[1])
  list(runs = tibble(grp = lab, x = seq_along(lv), xend = seq_along(lv)),
       prefix = "", complete = TRUE, fill = NA, ink = "grey20")
}

BAND_TOP <- 0.44
BAND_H   <- 0.28
BAND_GAP <- 0.04

band_y <- function(i) BAND_TOP - (i - 1) * (BAND_H + BAND_GAP)

band_geoms <- function(rows) {
  unlist(recursive = FALSE, purrr::imap(rows, \(r, i) {
    # One shade per cut, never varying inside a row: the shade is how you tell
    # which cut a chip belongs to, so it cannot also be carrying a distinction
    # between neighbouring chips. Neighbours are separated by the gap instead,
    # widened on a row that runs the whole width of the figure.
    pad <- if (r$complete) 0.38 else 0.45
    d <- r$runs |>
      mutate(ymax = band_y(i), ymin = ymax - BAND_H, ymid = ymax - BAND_H / 2,
             lab  = str_c(r$prefix, grp))
    list(
      geom_rect(data = d,
                aes(xmin = x - pad, xmax = xend + pad, ymin = ymin, ymax = ymax),
                fill = r$fill, inherit.aes = FALSE),
      geom_text(data = d, aes(x = (x + xend) / 2, y = ymid, label = lab),
                colour = r$ink, fontface = "bold", size = 1.5,
                inherit.aes = FALSE))
  }))
}

make_tiles <- function(stacked, column_labels, highlight = character(),
                       purity = TRUE) {
  hl <- stacked |> filter(culture_name %in% highlight)

  # Column order is fixed by the full label set rather than by whatever rows
  # survive filtering, so a subset figure keeps every column of the tree and
  # simply leaves the unused ones blank.
  lv <- column_labels |> arrange(plot_order) |> pull(tip_label)
  stacked <- stacked |> mutate(tip_label = factor(tip_label, levels = lv))
  hl <- hl |> mutate(tip_label = factor(tip_label, levels = lv))
  column_labels <- column_labels |> mutate(tip_label = factor(tip_label, levels = lv))

  # The chips sit in the gap between the top tile edge (y = 0.5) and the column
  # labels, so the labels are moved up by as many rows as there are. With no
  # chips nothing moves and the figure is unchanged.
  rows    <- c(compact(list(count_row(stacked, lv))), band_rows(lv))
  label_y <- if (!length(rows)) 0.45 else band_y(length(rows)) - BAND_H - 0.14

  ggplot(stacked, aes(x = tip_label, y = stack_row, fill = site_label)) +
  # show.legend = FALSE: the colour groups the labels by genus, which the label
  # text already names, so it needs no key of its own.
  geom_text(data = column_labels,
            aes(x = tip_label, y = label_y, label = taxon, color = genus),
            angle = 90, hjust = 0, vjust = 0.5, size = LABEL_SIZE,
            lineheight = LABEL_LINEHEIGHT,
            inherit.aes = FALSE, show.legend = FALSE) +
  scale_color_manual(values = genus_colors(cluster_labels$cluster_genus),
                     na.value = "grey60", name = "Genus", drop = FALSE) +
  ggnewscale::new_scale_color() +
  # Drawn before the tiles so a chip can never sit on top of one.
  (if (!length(rows)) NULL else band_geoms(rows)) +
  # Without the purity outline the tiles in a stack share an edge and a column
  # reads as one solid block, so a thin white separator stands in. White rather
  # than a colour: it has to say "different culture" without being read as a
  # fifth purity state.
  (if (purity) geom_tile(aes(color = mixture, linewidth = mixture))
   else geom_tile(colour = "white", linewidth = 0.4)) +
  # Inner neon box for highlighted strains: sits inside the purity outline so
  # both are legible at once.
  geom_tile(data = hl, aes(x = tip_label, y = stack_row),
            width = 0.80, height = 0.74,
            fill = NA, color = "#39FF14", linewidth = 0.7, inherit.aes = FALSE) +
  geom_richtext(aes(label = tile_label),
                fill = NA, label.color = NA,
                label.padding = unit(0, "pt"),
                size = 1.5, lineheight = 1.05) +
  # drop = TRUE because site_label is a factor holding every site: without it
  # the Great Lakes figures show a Lake Victoria key with nothing under it.
  # The values are named, so the colours stay pinned whichever sites are drawn.
  scale_fill_manual(values = site_colors, drop = TRUE) +
  # Outline flags evidence that the culture is not a single cyanobacterium.
  # NA means no ASVs were recovered, i.e. not assessed rather than clean, so it
  # is drawn as the plain default.
  # "single genus" is the metagenome verdict and is a weaker claim than "single
  # strain": 150 bp reads cannot separate 16S copies differing by a few bases,
  # so those cultures are only ever assessed at genus level. Paler green says
  # "clean as far as we can see" without claiming strain-level purity.
  (if (!purity) NULL else
   scale_color_manual(values = c("single strain"         = "forestgreen",
                                 "single genus"          = "#7fbf7b",
                                 "insufficient evidence" = "grey65",
                                 "multiple species/ASVs" = "darkorange",
                                 "multiple genera"       = "red"),
                      na.value = "grey65", name = "Culture purity",
                      breaks = c("single strain", "single genus",
                                 "multiple species/ASVs",
                                 "multiple genera", "insufficient evidence"))) +
  (if (!purity) NULL else
   scale_linewidth_manual(values = c("single strain" = 0.5,
                                     "single genus" = 0.5,
                                     "insufficient evidence" = 0.15,
                                     "multiple species/ASVs" = 0.7,
                                     "multiple genera" = 0.7),
                          na.value = 0.15, guide = "none")) +
  # Stack upward from the tree, and drop the y axis entirely - the position
  # carries no meaning beyond "how many cultures".
  # Upper expansion leaves room for the rotated column labels, which ggplot does
  # not account for when computing the panel range.
  scale_x_discrete(drop = FALSE) +
  scale_y_reverse(expand = expansion(add = c(0.5, LABEL_HEADROOM))) +
  scale_x_discrete(expand = expansion(add = 0.5)) +
  labs(x = NULL, y = NULL, fill = "Source") +
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank())
}

# The tree needs a fixed share of the height, not a fixed number of stack rows:
# with the deepest stack at 26, heights = c(1.2, 26) left it 4% of the panel.
# Sized from the data: tiles have to be wide enough to hold a culture name, so
# the canvas grows with the number of sequences rather than being fixed.
# 0.45 in per tile: "NanoHQ-savont" needs ~26 pt and 0.34 in gave only 24.
save_stacked <- function(stacked, tr, suffix, cladogram, highlight = character(),
                         caption = NULL, all_columns = NULL, purity = TRUE) {
  cp <- cap_branch_lengths(tr)
  # Support is scored for the tree this figure draws, so it is computed here
  # rather than set by each caller. Only the figures whose tips ARE clades can
  # be scored from the pruned replicates; on the per-sequence and
  # collaborator-group trees the tips are something else and nothing is drawn.
  TREE_SUPPORT <<- if (exists("clade_rep") &&
                       all(tr$tip.label %in% clade_rep$clade_label)) {
                     clade_tree_support(tr)
                   } else NULL
  cols <- (if (is.null(all_columns)) stacked else all_columns) |>
    distinct(tip_label, plot_order) |>
    mutate(genus = genus_of_label(tip_label),
           taxon = dual_render(str_squish(str_remove(tip_label, "\\s*\\[[^]]+\\]$"))))
  ms <- max(stacked$stack_row)

  p <- make_tree_panel(cladogram, cp) /
       make_tiles(stacked, cols, highlight, purity = purity) +
    plot_layout(heights = c(ms * 0.30, ms + LABEL_HEADROOM), guides = "collect") &
    theme(legend.position = "right")

  # Caption boxed in the same neon as the highlighted tiles, bottom right, so
  # the reason a listed strain is missing travels with the figure.
  if (!is.null(caption)) {
    p <- p + plot_annotation(
      caption = caption,
      theme = theme(plot.caption = ggtext::element_textbox_simple(
        size = 6.5, colour = "grey15", box.colour = "#39FF14", linewidth = 0.8,
        fill = NA, padding = unit(c(4, 5, 4, 5), "pt"),
        width = unit(3.6, "in"), halign = 0, hjust = 1, vjust = 0)))
  }
  print(p)

  ggsave(file.path(FIG_DIR, str_glue("culture_origin_stacked{suffix}.pdf")),
         width = max(12, n_distinct(cols$tip_label) * 0.45),
         height = max(6, (ms + LABEL_HEADROOM) * 1.3 * TILE_ROW_IN),
         limitsize = FALSE)
}

# ── The clade cut ────────────────────────────────────────────────────────────
# One column per clade rather than per unique sequence, for the third figure
# below. Tips separated by less than COLLAPSE_HEIGHT substitutions/site (~99%
# identity) are almost certainly the same organism -- including divergent rRNA
# operons of one genome, which otherwise split a culture across neighbouring
# columns.
#
# Computed before the per-sequence figures are saved, not after, because those
# figures draw the clades as a chip row and the ~97% group ids they also draw
# are numbered from the clade figure's column order. Numbering them from the
# sequence order instead would give the same group two different ids depending
# on which figure you read it off.
COLLAPSE_HEIGHT <- 0.01

seq_hclust <- hclust(as.dist(cophenetic.phylo(tr)), method = "average")

# cutree numbers its groups in the order it meets them, which is neither the
# order they appear on the figure nor anything a reader could predict. Numbered
# here left to right instead, so c1 is the leftmost column and the ids run up
# across the figure: these numbers exist to be pointed at, and a reader who has
# to hunt for c7 between c31 and c12 will not use them.
#
# That means the ids follow the tree's tip order, so they are only as
# reproducible as the tree is. See the note on freezing the treefile: the
# representative below is chosen by name rather than by position so that at
# least nothing else about the clade tree moves on its own.
#
# Ordering needs the clade tree, and the clade tree needs the representatives,
# so the representatives are picked against the raw cutree ids first and the
# ids assigned from the order that tree comes out in.
clade_raw <- cutree(seq_hclust, h = COLLAPSE_HEIGHT)

rep_raw <- tibble(tip_label = names(clade_raw), raw = unname(clade_raw)) |>
  group_by(raw) |> arrange(tip_label, .by_group = TRUE) |>
  slice_head(n = 1) |> ungroup()

raw_in_order <- ggtree(keep.tip(tr, rep_raw$tip_label))$data |>
  filter(isTip) |> arrange(y) |>
  transmute(raw = rep_raw$raw[match(label, rep_raw$tip_label)]) |>
  pull(raw)

clade_of <- setNames(match(clade_raw, raw_in_order), names(clade_raw))

clade_map <- tibble(tip_label = names(clade_of), clade = unname(clade_of)) |>
  group_by(clade) |>
  # Name the clade for its commonest member taxon, noting how many tips merged.
  mutate(clade_label = {
    tax <- str_squish(str_remove(tip_label, "\\s*\\[[^]]+\\]$"))
    # Plurality by default for both label sets; --clade-rule majority switches
    # to a strict majority with a genus fallback.
    top <- if (CLADE_RULE == "majority") {
             clade_consensus_label(tax)
           } else if (DUAL_LABELS) {
             # Vote on each database separately, so each line is the label that
             # database's own figure gives this clade. Voting on the joined
             # string instead would let a clade where the databases disagree
             # split its own vote and name itself from a minority combination.
             p <- str_split_fixed(tax, fixed(DUAL_SEP), length(DUAL_TAGS))
             str_c(map_chr(seq_along(DUAL_TAGS), \(i) plurality(p[, i])),
                   collapse = DUAL_SEP)
           } else {
             plurality(tax)
           }
    # The clade id has to be in the label: two clades sharing a dominant taxon
    # and a size produced identical labels, and since the label is the column
    # key that silently merged them into a single column.
    tag <- cut_letter(COLLAPSE_HEIGHT)
    if (n() > 1) str_c(top, " [", tag, clade, ": ", n(), " seqs]")
    else         str_c(top, " [", tag, clade, "]")
  }) |>
  ungroup()

# The member that stands for the clade in the tree, chosen by name rather than
# by position: slice_head() took whichever member the tip order happened to put
# first, so a rebuild could swap the representative and with it the clade
# tree's branch lengths.
clade_rep <- clade_map |> group_by(clade) |>
  arrange(tip_label, .by_group = TRUE) |> slice_head(n = 1) |> ungroup()
clade_tree <- keep.tip(tr, clade_rep$tip_label)

# ── Branch support for exactly the tree each figure draws ───────────────────
# Reviewer 2 asked which nodes fall below 95% support. IQ-TREE's own node
# labels cannot answer that: they score splits of the full 501-taxon tree, and
# these figures draw a tree collapsed to one tip per 99%-identity group, so
# after collapsing a node can stand for a different split from the one its
# label scored. The 1000 ultrafast-bootstrap replicates are therefore pruned to
# whatever tips a figure shows and the displayed splits counted directly --
# the same approach already used for the publication figure's own tree.
#
# Pruned in two stages because every clade figure is a subset of the clade
# tree: once down to the 41 clade representatives, then per figure from there,
# which is the difference between pruning 501 tips a thousand times per figure
# and pruning 41.
#
# Missing .ufboot (rule bootstrap_cyano_tree_with_miseq) is not an error: the
# figures build exactly as they did before, without support labels, and say so.
BOOT_FILE <- "results/cyano_tree_with_miseq/boot/cyano_16S_with_miseq.ufboot"

# Node support is only drawn where it is below this, because that is the
# question asked. Set to 101 to label every node, 0 to label none.
SUPPORT_MAX <- 95

clade_boot <- local({
  if (!file.exists(BOOT_FILE)) {
    cat(sprintf("no bootstrap trees at %s; support labels omitted\n", BOOT_FILE))
    return(NULL)
  }
  to_tree <- setNames(tip_labels$tree_label, tip_labels$tip_label)
  keep <- unname(to_tree[clade_rep$tip_label])
  stopifnot(!anyNA(keep))
  b <- lapply(read.tree(BOOT_FILE), keep.tip, tip = keep)
  class(b) <- "multiPhylo"
  cat(sprintf("bootstrap trees: %d replicates pruned to %d clade representatives\n",
              length(b), length(keep)))
  # Tips renamed to the clade labels the figures use, so a figure can prune
  # these by its own displayed tip labels.
  lapply(b, \(x) {
    x$tip.label <- clade_rep$clade_label[
      match(x$tip.label, unname(to_tree[clade_rep$tip_label]))]
    x
  }) |> (\(y) { class(y) <- "multiPhylo"; y })()
})

# Support for the splits of `tr`, which must be a tree whose tips are clade
# labels. The root carries no label of its own and its two children score the
# same unrooted split, so that value is kept once, on the smaller side.
clade_tree_support <- function(tr) {
  if (is.null(clade_boot) || Ntip(tr) < 4) return(NULL)
  b <- lapply(clade_boot, keep.tip, tip = tr$tip.label)
  class(b) <- "multiPhylo"
  d <- tibble(node = Ntip(tr) + seq_len(tr$Nnode),
              ufboot = round(prop.clades(tr, b, rooted = FALSE) / length(b) * 100))
  root_node <- Ntip(tr) + 1
  kids <- tr$edge[tr$edge[, 1] == root_node, 2]
  dup  <- if (length(kids) == 2 && all(kids > Ntip(tr))) {
    kids[which.max(map_int(kids, \(k) Ntip(extract.clade(tr, k))))]
  } else integer()
  d |> filter(node != root_node, !node %in% dup, !is.na(ufboot))
}

# Which columns a node subtends, so a weak node can be named in prose and in
# the audit table rather than only pointed at on the figure.
support_table <- function(tr, sup) {
  if (is.null(sup) || !nrow(sup)) return(NULL)
  ord <- ggtree(tr)$data |> filter(isTip) |> arrange(y) |> pull(label)
  sup |>
    mutate(columns = map_chr(node, \(k) {
             ids <- tip_tag(extract.clade(tr, k)$tip.label)
             pos <- sort(match(ids, tip_tag(ord)))
             str_c(tip_tag(ord)[pos[1]], "-", tip_tag(ord)[pos[length(pos)]])
           }),
           n_columns = map_int(node, \(k) Ntip(extract.clade(tr, k)))) |>
    arrange(ufboot)
}

# Set before each save_stacked call, like BAND_ROWS and TIP_IDS_HERE, because
# what the nodes are depends on which tree the figure draws.
TREE_SUPPORT <- NULL
clade_tree$tip.label <- clade_rep$clade_label[match(clade_tree$tip.label,
                                                    clade_rep$tip_label)]

clade_order <- ggtree(clade_tree)$data |> filter(isTip) |> arrange(y) |>
  transmute(tip_label = label, plot_order = row_number())

# The coarser cut, mapped onto the columns. Both cuts come off the same tree,
# so every ~99% clade falls entirely inside one coarser group. Numbered left to
# right like the clades, which by now just means ordering on the smallest clade
# id a group contains.
# One entry per coarser cut, finest first, each carrying the clade -> id map the
# chip rows and the membership table are both drawn from.
# Cutting the sequence tree at one height and numbering the resulting groups
# left to right, as a clade_label -> group id map. Factored out of COARSE below
# so the publication figure can ask for the identity levels it wants to show
# whatever --group-height this run was given.
coarse_cut_map <- function(h) {
  group_raw <- cutree(seq_hclust, h = h)
  g <- clade_map |>
    mutate(raw = unname(group_raw[tip_label])) |>
    distinct(clade_label, clade, raw) |>
    group_by(raw) |>
    mutate(first_clade = min(clade)) |>
    ungroup() |>
    mutate(grp = dense_rank(first_clade)) |>
    distinct(clade_label, grp)
  setNames(g$grp, g$clade_label)
}

COARSE <- imap(GROUP_HEIGHTS, \(h, i) {
  by_clade <- coarse_cut_map(h)
  merged <- tibble(grp = unname(by_clade)) |> count(grp) |> filter(n > 1)
  cat(sprintf("cut at h=%.3f (%s): %d clades -> %d groups; %d groups merge %d clades\n",
              h, cut_letter(h), length(by_clade), n_distinct(by_clade),
              nrow(merged), sum(merged$n)))
  list(h = h, prefix = cut_prefix(h),
       by_clade = by_clade,
       fill = BAND_FILL_COARSE[[min(i, length(BAND_FILL_COARSE))]],
       ink  = BAND_INK_COARSE[[min(i, length(BAND_INK_COARSE))]])
})

# The ~97% cut by its old name, for the publication figure and the membership
# table, which both report that one cut specifically.
GROUP97 <- {
  i <- detect_index(COARSE, \(x) isTRUE(all.equal(x$h, 0.03)))
  if (i == 0) NULL else COARSE[[i]]$by_clade
}
GROUP97_TAG <- cut_prefix(0.03)

# ── First two versions: one column per sequence ──────────────────────────────
# Both coarser cuts apply here: the ~99% clades that become the columns of the
# third figure, and the ~97% groups over those.
if (length(COARSE)) {
  BAND_ROWS <- c(
    list(list(map = clade_of, prefix = cut_prefix(COLLAPSE_HEIGHT), complete = TRUE,
              fill = BAND_FILL_99, ink = BAND_INK_99)),
    map(COARSE, \(x)
        list(map = setNames(unname(x$by_clade[clade_map$clade_label]),
                            clade_map$tip_label),
             prefix = x$prefix, complete = TRUE,
             fill = x$fill, ink = x$ink)))
}

save_stacked(stacked, tr, "_cladogram",     cladogram = TRUE)
save_stacked(stacked, tr, "_branchLengths", cladogram = FALSE)

# ── Third version: the clades as columns ─────────────────────────────────────
# A column is already a ~99% clade here, so only the ~97% groups are coarser.
# A column here is already a ~99% clade, so the clade cut maps one box to one
# column: it is the id the tree tips used to carry, moved down beside the
# coarser rows where it can be read against them.
CLADE_BY_LABEL <- clade_map |> distinct(clade_label, clade) |>
  (\(d) setNames(d$clade, d$clade_label))()

# ── Superscript marks: what was sequenced, and how the sequence was resolved ──
# method_short packs two independent facts into one string ("NanoHQ-savont" = a
# high-depth nanopore amplicon run, resolved as a savont ASV). The screen
# figures print it as a second line under every culture name, which on a printed
# figure costs more room than it earns. Here each fact becomes one superscript
# glyph after the name and the key is spelled out once at the foot.
#
# Letters for the library, reference marks for the resolution: two alphabets, so
# a reader never has to work out which key a glyph belongs to. a-d once prefixed
# the identity chip ids as well; those now read c99_, c97_, c95_, and c90_, so
# the two uses cannot be confused at all.
MARK_LIBRARY <- c("NanoHQ" = "a", "Nano" = "b", "MiSeq" = "c", "MG" = "d")
MARK_LIBRARY_KEY <- c(
  "a" = "nanopore amplicon, near-full-length 16S (high-depth run)",
  "b" = "nanopore amplicon, near-full-length 16S",
  "c" = "MiSeq amplicon, V4 only (253 bp)",
  "d" = "shotgun metagenome")
MARK_METHOD <- c("savont" = "*", "VC" = "†", "ref" = "‡")
MARK_METHOD_KEY <- c(
  "*"      = "amplicon sequence variant",
  "†" = "variant-called consensus",
  "‡" = "best-matching reference only")

culture_marks <- function(method_short) {
  plat <- str_extract(method_short, "^[^-]+")
  res  <- str_extract(method_short, "(?<=-).+")
  # A MiSeq culture carries no suffix: its sequence is a DADA2 ASV, the same
  # kind of call savont makes on the nanopore reads, so it takes the same mark.
  res  <- if_else(plat == "MiSeq", "savont", res)
  m <- str_c(unname(MARK_LIBRARY[plat]), unname(MARK_METHOD[res]))
  if (anyNA(m)) {
    stop("unmapped method_short: ",
         str_c(unique(method_short[is.na(m)]), collapse = ", "))
  }
  m
}

pub_mark_key <- function() {
  # Real spaces and a dot separator: gridtext does not expand HTML entities, so
  # &nbsp; came out as nothing at all and ran the items together.
  # The symbol is set at full size and bold in the key, not raised as it is on
  # a tile: a superscript asterisk at 7 pt is a speck, and the key is the one
  # place the reader has to be able to tell * from the daggers.
  # <b> rather than markdown's **: one of the symbols IS an asterisk, so
  # "**" + "*" + "**" parsed as five asterisks and printed as "*****".
  item <- function(sym, txt) str_c("<b>", sym, "</b> ", txt)
  sep  <- "   ·   "
  str_c("<b>Sequenced as</b>   ",
        str_c(item(names(MARK_LIBRARY_KEY), MARK_LIBRARY_KEY), collapse = sep),
        "<br><b>Sequence resolved as</b>   ",
        str_c(item(names(MARK_METHOD_KEY), MARK_METHOD_KEY), collapse = sep))
}

# ── Identity rows for the publication figure ─────────────────────────────────
# The chip rows are drawn at fixed identity levels rather than at whatever
# --group-height this run was given, so the published figure always carries the
# same four rows and each one is labelled with the identity it stands for. The
# labels sit off the right-hand end of each row, which is the only place they
# can be read against the row without covering a chip.
PUB_ANI_HEIGHTS <- c(0.01, 0.03, 0.05, 0.10)

pub_ani_rows <- function(lv) {
  maps <- map(PUB_ANI_HEIGHTS, \(h)
              if (isTRUE(all.equal(h, COLLAPSE_HEIGHT))) CLADE_BY_LABEL
              else coarse_cut_map(h))
  fills <- c(BAND_FILL_99, BAND_FILL_COARSE)
  inks  <- c(BAND_INK_99,  BAND_INK_COARSE)
  rows <- list()
  for (i in seq_along(PUB_ANI_HEIGHTS)) {
    runs <- band_runs(lv, maps[[i]], complete = TRUE)
    if (is.null(runs)) next
    rows[[length(rows) + 1]] <- list(
      runs   = runs,
      prefix = cut_prefix(PUB_ANI_HEIGHTS[i]),
      # "identity" is the legend title now, so the entries need only the number;
      # four lines repeating the word is clutter in a gap this size.
      label  = sprintf("~%g%%", round(100 * (1 - PUB_ANI_HEIGHTS[i]))),
      fill   = fills[[min(i, length(fills))]],
      ink    = inks[[min(i, length(inks))]])
  }
  rows
}

BAND_ROWS <- c(
  list(list(map = CLADE_BY_LABEL, prefix = cut_prefix(COLLAPSE_HEIGHT),
            complete = TRUE, fill = BAND_FILL_99, ink = BAND_INK_99)),
  map(COARSE, \(x)
      list(map = x$by_clade, prefix = x$prefix, complete = TRUE,
           fill = x$fill, ink = x$ink)))

# Every figure from here to the resolved-tree one below is drawn on the clade
# tree, so none of them numbers its tips.
TIP_IDS_HERE <- FALSE

stacked_clade <- stacked |>
  mutate(clade_label = clade_map$clade_label[match(tip_label, clade_map$tip_label)]) |>
  select(-tip_label, -plot_order, -stack_row, -site_traits) |>
  rename(tip_label = clade_label) |>
  inner_join(clade_order, by = "tip_label") |>
  # site_traits has to be recomputed against the new grouping: carried over from
  # the per-sequence stacks it would order sites by the wrong counts, and could
  # split a site across the stack instead of keeping it in one block.
  group_by(tip_label, site_label) |>
  mutate(site_traits = sum(traits_any)) |>
  ungroup() |>
  arrange(plot_order, desc(site_traits), site_label, desc(traits_any), culture_name) |>
  group_by(tip_label) |>
  mutate(stack_row = row_number()) |>
  ungroup()

cat(sprintf("collapsed %d sequences into %d clades at h=%.3f; deepest stack %d\n",
            n_tips, n_distinct(stacked_clade$tip_label), COLLAPSE_HEIGHT,
            max(stacked_clade$stack_row)))

# One row per culture: which group it falls in at each cutoff drawn, what to
# call it, and how far that name is supported. This is the table meant to be
# sent out, so it is deliberately short -- every column someone could read the
# wrong way is a column that will be read the wrong way -- and the full
# per-rank lineages live in culture_taxonomy_silva_vs_gtdb.tsv instead.
if (!is.na(CLADES_TSV)) {
  clade_cols <- clade_order |>
    transmute(clade_label = tip_label, clade_column = plot_order)
  # One column per cut, named for the letter its chips are drawn with and the
  # identity it stands for, so a group id on a figure can be found here without
  # a key. group_a_99 is the clade itself: the columns of the clade figures.
  coarse_cols <- reduce(
    COARSE,
    \(acc, x) left_join(
      acc,
      tibble(clade_label = names(x$by_clade),
             !!str_c("group_", cut_letter(x$h), "_", (1 - x$h) * 100) := unname(x$by_clade)),
      by = "clade_label"),
    # group_a_99 is the clade cut itself -- the columns of the clade figures --
    # so it is seeded here rather than coming out of COARSE, which holds only
    # the cuts drawn over those columns.
    .init = clade_map |> distinct(clade_label, group_a_99 = clade))

  # A rank-capped label ("Nostocaceae (family)", "unclassified") names no
  # genus, and saying so is the point of the genus_support column below.
  genus_of <- function(v) {
    g <- split_name(v)[, 1]
    if_else(str_detect(v, "\\((family|order)\\)$") | v == "unclassified", NA_character_, g)
  }
  labels_by_clade <- tibble(
    clade_label = unique(clade_map$clade_label)) |>
    mutate(taxa = str_squish(str_remove(clade_label, "\\s*\\[[^]]+\\]$")))
  if (DUAL_LABELS) {
    p3   <- str_split_fixed(labels_by_clade$taxa, fixed(DUAL_SEP), length(DUAL_TAGS))
    src  <- unname(DUAL_TAGS)
    gens <- do.call(cbind, map(seq_along(src), \(i) genus_of(p3[, i])))
    pick <- function(nm) gens[, match(nm, src)]
    # SILVA is the genus of record, and the same genus the columns are coloured
    # and legended by, so the table and the figure cannot disagree. The others
    # stand in only where SILVA has nothing to say -- CyanoSeq next, being the
    # one curated for the cyanobacteria.
    chosen <- coalesce(pick("silva"), pick("cyanoseq"), pick("gtdb"))
    labels_by_clade <- labels_by_clade |>
      mutate(genus = chosen,
             genus_support = str_c(rowSums(gens == chosen, na.rm = TRUE),
                                   " of ", length(src)),
             # Each database's own name for the clade, exactly as that line of
             # the figure's column label reads. Rank-capped where the identity
             # did not support more, so "<Genus> sp." means no species was
             # supported rather than a species called "sp.", and CyanoSeq's
             # column is always genus-level because CyanoSeq assigns no species.
             taxon_silva    = p3[, match("silva",    src)],
             taxon_gtdb     = p3[, match("gtdb",     src)],
             taxon_cyanoseq = p3[, match("cyanoseq", src)])
  } else {
    labels_by_clade <- labels_by_clade |>
      mutate(genus = genus_of(taxa), genus_support = "1 of 1",
             taxon_silva = NA_character_, taxon_gtdb = NA_character_,
             taxon_cyanoseq = NA_character_)
  }
  labels_by_clade <- labels_by_clade |> select(-taxa)

  write_tsv(
    stacked |>
      transmute(isolate_name, culture_name, duplicate_of, site_label,
                sampling_month, traits, in_analysis, traits_ch2,
                in_analysis_ch2, method_short, purity = mixture,
                # The one caveat a reader has to carry out of the methods
                # column: a 253 bp V4 fragment cannot separate these genera to
                # species, so a group built partly from V4 rests on coarser
                # evidence than its id suggests.
                sequence = if_else(method_short == "MiSeq",
                                   "V4 only (253 bp)", "near-full-length 16S"),
                clade_label = clade_map$clade_label[match(tip_label, clade_map$tip_label)]) |>
      left_join(clade_cols,  by = "clade_label") |>
      left_join(coarse_cols, by = "clade_label") |>
      left_join(labels_by_clade, by = "clade_label") |>
      arrange(clade_column, isolate_name) |>
      # isolate_name leads: it is the name the trait data and the manuscript
      # use, and culture_name is kept beside it only so a row can still be
      # traced back to our sequencing records.
      select(isolate_name, culture_name, duplicate_of, site_label,
             sampling_month, traits, in_analysis, traits_ch2, in_analysis_ch2,
             method_short, sequence, purity, genus_support,
             starts_with("group_"),
             genus, taxon_silva, taxon_gtdb, taxon_cyanoseq),
    CLADES_TSV)
  cat(sprintf("wrote %s\n", CLADES_TSV))
}

# The same rows, keyed for machines rather than for people: the per-sequence
# cluster key the sequence-level taxonomy joins on, the figure column, and the
# labels still joined as one string. Not for sending out.
if (!is.na(CLADES_FULL_TSV)) {
  write_tsv(
    stacked |>
      transmute(culture_name, isolate_name, lake, site_label, traits,
                in_analysis, traits_ch2, in_analysis_ch2, method_short,
                column_key  = str_extract(tip_label, "\\[([^]]+)\\]$", group = 1),
                column_id   = tip_tag(tip_label),
                column_taxa = str_squish(str_remove(tip_label, "\\s*\\[[^]]+\\]$")),
                clade_label = clade_map$clade_label[match(tip_label, clade_map$tip_label)]) |>
      mutate(clade     = as.integer(str_extract(clade_label,
                                      str_c("(?<=\\[", cut_letter(COLLAPSE_HEIGHT), ")\\d+"))),
             clade_id  = tip_tag(clade_label),
             clade_taxa = str_squish(str_remove(clade_label, "\\s*\\[[^]]+\\]$"))) |>
      left_join(clade_cols,  by = "clade_label") |>
      left_join(coarse_cols, by = "clade_label") |>
      arrange(clade_column, culture_name) |>
      select(culture_name, isolate_name, lake, site_label, traits, in_analysis,
             traits_ch2, in_analysis_ch2, method_short, clade, clade_id,
             clade_column, clade_taxa, starts_with("group_"), column_key,
             column_id, column_taxa),
    CLADES_FULL_TSV)
  cat(sprintf("wrote %s\n", CLADES_FULL_TSV))
}

# The support behind every node of the clade tree, weakest first, so the
# nodes the figure marks in red can be named and discussed rather than only
# pointed at. Written whether or not any node is weak.
if (!is.null(clade_boot)) {
  sup_tbl <- support_table(clade_tree, clade_tree_support(clade_tree))
  if (!is.null(sup_tbl)) {
    f <- file.path(FIG_DIR, "clade_tree_node_support.tsv")
    write_tsv(sup_tbl |> select(node, ufboot, n_columns, columns), f)
    cat(sprintf("node support: %d of %d nodes below %d%% (%s); wrote %s\n",
                sum(sup_tbl$ufboot < SUPPORT_MAX), nrow(sup_tbl), SUPPORT_MAX,
                str_c(sup_tbl$ufboot[sup_tbl$ufboot < SUPPORT_MAX],
                      collapse = " "), f))
  }
}

save_stacked(stacked_clade, clade_tree, "_clades", cladogram = FALSE)

shown <- intersect(anya_strains, stacked_clade$culture_name)
cat(sprintf("Anya strains highlighted: %d of %d (%s)\n",
            length(shown), length(anya_strains),
            paste(setdiff(anya_strains, shown), collapse = ", ")))

# ── Which isolates each trait figure draws ──────────────────────────────────
# Straight from the collaborator's 2026-11 table, which names four nested sets
# (see culture_metadata.R). Nothing is excluded by name here any more: the
# hand-maintained drop list and the "Multiple genera" category of the older
# table both did this job before, and both are superseded.
#
# What changed, and why it is not a silent change:
#   * the three cultures she now excludes -- 02SB321, 02SB308 (2SB308 here),
#     SM81 -- are exactly the three our own purity column calls "multiple
#     genera", so her standard and ours now agree by construction rather than
#     by two lists being kept in step.
#   * five cultures the older table categorised "Multiple genera" (09WE386,
#     GB227, 14SB345, 04WE367, ESB332) are back in. Every cyanobacterial ASV in
#     all five is Dolichospermum -- n_genera == 1 for each -- and her own
#     group_species_final for each is a single Dolichospermum species, so that
#     category was not recording a second cyanobacterial genus.
#   * SS227 is no longer dropped by name. Her table lists this strain as SS277
#     and carries the flags on our SS277 row, so our SS227 row drops out of
#     every trait figure on its own.
#
# Trait-measured cultures only, on the full clade tree: every column is kept so
# the empty ones show where no trait-measured strain sits.
stacked_traits <- stacked_clade |>
  filter(in_analysis_ch2) |>
  group_by(tip_label) |> mutate(stack_row = row_number()) |> ungroup()

cat(sprintf("trait-measured cultures: %d across %d of %d clades\n",
            n_distinct(stacked_traits$culture_name),
            n_distinct(stacked_traits$tip_label), n_distinct(stacked_clade$tip_label)))

save_stacked(stacked_traits, clade_tree, "_clades_traitsOnly", cladogram = FALSE,
             all_columns = stacked_clade)

# ── Trait-measured, narrowed to the taxa of interest ─────────────────────────
# Drops lineages that are not the subject of the trait work (picocyanobacteria,
# the filamentous odds and ends, and the non-photosynthetic LMEP-10873) plus the
# Lake Victoria isolates. Unlike the figure above these columns are removed
# outright rather than left blank -- they are out of scope, not merely empty.
drop_taxa <- str_c(c("Nodosilinea sp015207395", "LMEP-10873 sp005110395",
                     "Pseudanabaena", "Vulcanococcus", "Trichodesmium",
                     "Sphaerospermopsis", "Stigonema"), collapse = "|")

# Columns are the full clade set minus the excluded taxa, so in-scope clades
# with no trait-measured strain still show as blanks -- the point of the
# traits-only figure. Only the named lineages disappear entirely.
focus_columns <- stacked_clade |> filter(!str_detect(tip_label, drop_taxa))

# in_analysis is Great Lakes only, so the Lake Victoria filter that used to sit
# here is now part of the flag rather than a second rule applied over it.
stacked_focus <- stacked_traits |>
  filter(in_analysis, !str_detect(tip_label, drop_taxa)) |>
  group_by(tip_label) |> mutate(stack_row = row_number()) |> ungroup()

excluded_cols <- setdiff(unique(stacked_clade$tip_label), unique(focus_columns$tip_label))
cat(sprintf("focus figure: %d cultures across %d clades (%d taxa columns removed, %d empty columns dropped)\n",
            n_distinct(stacked_focus$culture_name),
            n_distinct(stacked_focus$tip_label),
            length(excluded_cols),
            n_distinct(focus_columns$tip_label) - n_distinct(stacked_focus$tip_label)))
cat("columns removed by taxon filter:\n")
walk(sort(excluded_cols), \(x) cat("   -", x, "\n"))
cat(sprintf("Lake Victoria cultures removed: %d\n",
            n_distinct(stacked_traits$culture_name[!stacked_traits$in_analysis &
                                                   stacked_traits$lake == "Lake Victoria"])))

# Unlike the wider traits-only figure, empty columns are dropped here rather than
# left blank: this variant is already narrowed to the taxa of interest, so a
# clade with no trait-measured culture is not informative negative space.
focus_tree <- keep.tip(clade_tree, unique(stacked_focus$tip_label))
save_stacked(stacked_focus, focus_tree, "_clades_traitsOnly_focus", cladogram = FALSE)

# The same figure without the purity outlines, for showing the isolate set
# without inviting a question about culture purity. Nothing else changes, so the
# two can be read against each other column for column.
save_stacked(stacked_focus, focus_tree, "_clades_traitsOnly_focus_noPurity",
             cladogram = FALSE, purity = FALSE)

# ── Same figure, second line = the collaborator's species group ──────────────
# Swaps the sequencing/resolution shorthand for group_species_final, so their
# call can be read against the clade a culture actually sits in. Genus is
# abbreviated ("Microcystis_aeruginosa_complex" -> "M. aeruginosa complex") to
# fit the tile; cultures absent from their table show a dash rather than blank,
# so "not in their table" is distinguishable from "no call".
# Keys are normalised (upper-cased, leading zeros dropped) and drawn from all
# three id columns, exactly as has_traits() matches. Joining a normalised key to
# a raw culture_name silently missed every name whose spelling differed -- e.g.
# 02SB263 against the key 2SB263 -- which showed up as a spurious dash.
their_groups <- read_csv(trait_table_file, show_col_types = FALSE) |>
  filter(!is.na(group_species_final)) |>
  select(group_species_final, unified_isolate_id, isolate_id_canonical,
         jinny_sample_name) |>
  pivot_longer(-group_species_final, values_to = "id") |>
  filter(!is.na(id)) |>
  transmute(key = apply_culture_alias(normalise_culture(id)), their_group = group_species_final) |>
  distinct(key, .keep_all = TRUE)

abbrev_taxon <- function(x) {
  x <- str_replace_all(x, "_", " ")
  str_replace(x, "^(\\S)\\S+\\s", "\\1. ")
}

with_carol_labels <- function(df) {
  df |>
    mutate(key = normalise_culture(culture_name)) |>
    left_join(their_groups, by = "key") |>
    mutate(second_line = coalesce(abbrev_taxon(their_group), "\u2014"),
           tile_label = str_c(
             if_else(traits_any,
                     str_c("<span style='font-size:6pt'>**", tile_name, "**</span>"),
                     str_c("<span style='font-size:4.2pt'>", tile_name, "</span>")),
             "<br><span style='font-size:3.4pt;color:#404040'>", second_line, "</span>"))
}

stacked_focus_groups <- with_carol_labels(stacked_focus)

cat(sprintf("Carol-groups figure: %d of %d cultures carry a group_species_final call\n",
            sum(!is.na(stacked_focus_groups$their_group)), nrow(stacked_focus_groups)))

save_stacked(stacked_focus_groups, focus_tree,
             "_clades_traitsOnly_focus_CarolGroups", cladogram = FALSE)

# ── Same again on the fully-resolved tree ────────────────────────────────────
# Columns are individual sequences rather than clades, so cultures that the
# clade collapse merged are separated here. Same filters otherwise: trait
# cultures only, the focus taxa, no Lake Victoria, empty columns dropped.
stacked_focus_seq <- stacked |>
  filter(in_analysis, !str_detect(tip_label, drop_taxa)) |>
  group_by(tip_label, site_label) |>
  mutate(site_traits = sum(traits_any)) |>
  ungroup() |>
  arrange(plot_order, desc(site_traits), site_label, desc(traits_any), culture_name) |>
  group_by(tip_label) |>
  mutate(stack_row = row_number()) |>
  ungroup() |>
  with_carol_labels()

seq_tree <- keep.tip(tr, unique(stacked_focus_seq$tip_label))

# Columns are sequences again, so the tip numbers come back: there is no chip
# row naming them here, since no cut of our tree matches these columns.
TIP_IDS_HERE <- TRUE

cat(sprintf("resolved-tree version: %d cultures across %d sequences (vs %d clades)\n",
            n_distinct(stacked_focus_seq$culture_name),
            n_distinct(stacked_focus_seq$tip_label),
            n_distinct(stacked_focus$tip_label)))

save_stacked(stacked_focus_seq, seq_tree,
             "_resolved_traitsOnly_focus_CarolGroups", cladogram = FALSE)

TIP_IDS_HERE <- FALSE

save_stacked(
  stacked_clade, clade_tree, "_clades_anya", cladogram = FALSE,
  highlight = anya_strains,
  caption = paste0(
    "Neon boxes mark the strains Anya worked with (11 of 12 shown).<br>",
    "**02WE242B is not shown.** It is spelled 2WE242B in the data ",
    "(the leading zero is not used), but that is not why it is absent: ",
    "the culture yielded 0 cyanobacterial reads, so there is no sequence ",
    "to place it on and it appears in no version of this figure."))

write_tsv(stacked |> arrange(plot_order, stack_row) |>
            select(tip_label, stack_row, culture_name, isolate_name, lake,
                   site_label, traits, in_analysis, traits_ch2,
                   in_analysis_ch2, method_short),
          LAYOUT_TSV)

cat("\n=== cultures per method ===\n")
stacked |> count(method_short, sort = TRUE) |> print()

# ── Publication renderer ─────────────────────────────────────────────────────
# save_stacked() is built for reading a figure on screen: purity outlines, the
# resolution method under every name, a caption, and a genus legend covering
# every genus in the study whether or not it is on the plot. All of that is
# noise in a printed figure, and all of it costs the space that makes small type
# legible.
#
# This strips the figure to lake fill, culture name, and the tree, and sizes the
# canvas from the data so the type lands at a fixed point size rather than being
# scaled by whatever ggsave was told. Everything is specified in points and
# inches so the figure is correct at 100%: no shrinking it to fit a column.
# Sized from the longest string each dimension has to hold: culture names run to
# 7 characters, so a column needs ~25 pt of type plus padding; the longest column
# name ("Microcystis aeruginosa complex") is 30 characters, so the headroom above
# the tiles is ~75 pt of rotated 5 pt type.
PUB_COL_W      <- 0.40    # in, one column
PUB_TILE_H     <- 0.130   # in, one culture row
PUB_LABEL_H    <- 1.40    # in, headroom for the rotated column names (bold, so wider)
PUB_TREE_H     <- 1.00    # in
# The lake legend sits INSIDE the tile panel, in the empty space under the
# short Microcystis stacks on the left, so it costs no width at all. Coordinates
# are panel-relative; the y axis is reversed, so a low value is the bottom.
# Anchored by its BOTTOM-left corner just above the panel floor, so it grows
# upward into the empty space rather than being centred on a fixed height: when
# the deepest stack shrank from 19 to 17 the panel got shorter and a centred
# legend rode up into the tiles above it.
PUB_LEGEND_XY  <- c(0.115, 0.012)
PUB_NAME_PT    <- 6.0
PUB_COLLABEL_PT<- 5.6
PUB_LEGEND_PT  <- 7.5

# The genus palette is tuned for points on white, and its lighter members
# (Nodularia especially) are hard to read as 5 pt type. Text gets a darkened
# copy; the tree points keep the exact study colours, so the two figures still
# match by hue.
darken <- function(cols, f = 0.72) {
  m <- grDevices::col2rgb(cols) * f
  out <- grDevices::rgb(m[1, ], m[2, ], m[3, ], maxColorValue = 255)
  set_names(out, names(cols))
}

# Dark lake fills need light type. Luminance rather than a hand-kept list, so a
# palette change cannot leave black text on a dark tile.
tile_text_color <- function(fill) {
  m <- grDevices::col2rgb(fill)
  lum <- 0.299 * m[1, ] + 0.587 * m[2, ] + 0.114 * m[3, ]
  if_else(lum < 140, "grey98", "grey10")
}

# PUB_SCALE_LEN is the scale-bar length, in substitutions per site.
PUB_SCALE_LEN  <- 0.02

# Node labels are ultrafast bootstrap support (%, 1000 replicates), computed for
# the displayed taxa. Every value is drawn by default, weak ones included: the
# low support inside Dolichospermum and Microcystis is exactly where the column
# order is uncertain, and hiding it would make the tree look better resolved than
# it is. Raise PUB_BOOT_MIN (50 or 70 are conventional) for a thresholded display.
PUB_BAND_H     <- 0.105   # in, one chip row
PUB_COUNT_H    <- 0.085   # in, the isolate-count row
PUB_COUNT_PT   <- 4.4
PUB_BAND_PT    <- 4.4
PUB_BOOT_PT    <- 5.0
PUB_BOOT_MIN   <- 0
PUB_KEY_PT     <- 7.0     # the superscript key under the figure
PUB_KEY_H      <- 0.42    # in, the strip it sits in

# Width of a string as it will actually be drawn, in inches. A per-character
# estimate is not good enough for the rotated column names: the space above the
# tiles is sized from the longest of them, and at 0.56 in per character "Dolicho
# spermum" came out short enough that the panel clipped its last letter.
text_in <- function(x, pt, face = "bold") {
  vapply(x, \(st) grid::convertWidth(
    grid::grobWidth(grid::textGrob(st, gp = grid::gpar(fontsize = pt,
                                                       fontface = face))),
    "in", valueOnly = TRUE), numeric(1), USE.NAMES = FALSE)
}

save_stacked_pub <- function(stacked, tr, suffix, support = NULL,
                             col_groups = NULL, ani_rows = NULL,
                             marks = FALSE, purity = FALSE,
                             col_w = PUB_COL_W, tile_h = PUB_TILE_H,
                             tree_h = PUB_TREE_H, label_h_in = PUB_LABEL_H,
                             name_pt = PUB_NAME_PT, collabel_pt = PUB_COLLABEL_PT,
                             legend_pt = PUB_LEGEND_PT, band_pt = PUB_BAND_PT,
                             count_pt = PUB_COUNT_PT, boot_pt = PUB_BOOT_PT,
                             band_h = PUB_BAND_H, count_h = PUB_COUNT_H,
                             scale_len = PUB_SCALE_LEN,
                             legend_xy = PUB_LEGEND_XY, key_pt = PUB_KEY_PT,
                             legend_bottom = FALSE, wrap_taxon = FALSE,
                             label_fit = FALSE, chip_counts = FALSE,
                             ani_legend = FALSE, key = TRUE, device = NULL) {
  # Branch lengths are drawn exactly as inferred. cap_branch_lengths() exists for
  # the ~400-tip tree, where one deep split was about half of total depth and
  # flattened everything else; on these small trees it truncated a single
  # internal branch, bought 7.3% of depth, and cost both a to-scale tree and a
  # red tick that would need explaining in a figure with no caption.
  cols <- stacked |>
    distinct(tip_label, plot_order) |>
    mutate(genus = genus_of_label(tip_label),
           taxon = dual_render(str_squish(str_remove(tip_label, "\\s*\\[[^]]+\\]$"))))
  ms <- max(stacked$stack_row)

  # Genus keeps its colour on the column names only -- no tip points and no
  # legend key: every column name already begins with its genus, so a dot and a
  # key would restate what the label says, and the key costs ~0.4 in of width in
  # a figure whose whole point is to be small. Flip the guide back on if a key is
  # wanted; `limits` already restricts it to the genera on the plot.
  genera_shown <- cols |> distinct(genus) |> pull(genus) |> as.character() |> sort()
  pal <- genus_colors(cluster_labels$cluster_genus)

  lv <- cols |> arrange(plot_order) |> pull(tip_label)
  stacked <- stacked |>
    mutate(tip_label = factor(tip_label, levels = lv),
           name_color = tile_text_color(site_colors[as.character(site_label)]),
           pub_label = if (marks)
                         # A space before the superscript: run together, the
                         # mark reads as part of the culture name.
                         str_c(tile_name, " <sup>",
                               culture_marks(method_short), "</sup>")
                       else tile_name)
  # Genus on one line, epithet under it. Rotated, a column name is as tall as
  # it is long, and "Dolichospermum sp015207875" set on one line forces nearly
  # an inch and a half of empty band between the tree and the tiles. Only names
  # that are still a single line are split: a dual-database label is already two
  # lines and splitting it again would give four.
  if (wrap_taxon) {
    cols <- cols |>
      mutate(taxon = if_else(
        str_detect(taxon, "\n"), taxon,
        {
          m <- split_name(taxon)
          if_else(m[, 2] == "", m[, 1], str_c(m[, 1], "\n", m[, 2]))
        }))
  }
  cols <- cols |> mutate(tip_label = factor(tip_label, levels = lv))
  n_col <- length(lv)
  # Cultures per column, for Reviewer 2. Either its own row under the chips or,
  # with chip_counts, written into the ~99% chip itself.
  col_n <- as.integer(table(factor(as.character(stacked$tip_label), levels = lv)))

  # ── Chip rows ──────────────────────────────────────────────────────────────
  # Heights are in inches converted to rows rather than in rows directly: a row
  # here is ~0.13-0.20 in against ~0.55 in on the screen figures, so the shared
  # constants would draw a chip two points tall.
  bh  <- band_h / tile_h
  bgap <- 0.30 * bh
  bands <- NULL; ani_df <- NULL; ani_lab <- NULL; ani_fills <- NULL
  y_cursor <- 0.44

  if (!is.null(ani_rows) && length(ani_rows)) {
    # One row per identity level, finest nearest the tiles, each labelled off
    # the right-hand end with the identity it stands for -- the only place the
    # label can be read against its row without covering a chip.
    ani_df <- imap(ani_rows, \(r, i) {
      ymax <- 0.44 - (i - 1) * (bh + bgap)
      # The count rides in the finest row's chip, after the id: that row is one
      # chip per column, so its chip is the only one whose span is the column
      # the count belongs to. "n = " is written once, on the leftmost chip,
      # exactly as the separate count row used to do it.
      lab <- if (!chip_counts || i != 1) str_c(r$prefix, r$runs$grp) else {
        n <- map2_int(r$runs$x, r$runs$xend, \(a, b) sum(col_n[a:b]))
        str_c(r$prefix, r$runs$grp, ", n = ", n)
      }
      r$runs |> mutate(ymax = ymax, ymin = ymax - bh, ymid = ymax - bh / 2,
                       lab = lab,
                       fill = r$fill, ink = r$ink, row_label = r$label)
    }) |> bind_rows()
    ani_lab  <- ani_df |> distinct(row_label, ymid)
    # Finest first, which is both the drawing order and the order the legend
    # should read in.
    ani_fills <- ani_df |> distinct(row_label, fill) |> deframe()
    y_cursor <- min(ani_df$ymin)
  } else if (!is.null(col_groups) && nrow(col_groups)) {
    # The ~97% chips on the their-tree figure. Its columns are the
    # collaborator's species groups, not our clades, so unlike everywhere else a
    # column need not sit inside a single one of our groups: where it does not,
    # the chip names every group the column draws on ("g19/21") and is never
    # merged with a neighbour, because a bar spanning two columns has to mean
    # they are one group. Only columns wholly inside the same group are joined.
    d <- tibble(tip_label = as.character(lv), idx = seq_along(lv)) |>
      left_join(col_groups |> mutate(tip_label = as.character(tip_label)),
                by = "tip_label") |>
      filter(!is.na(glab))
    if (nrow(d)) {
      n <- nrow(d)
      brk <- if (n == 1) TRUE else {
        c(TRUE, d$glab[-1] != d$glab[-n] | !d$single[-1] | !d$single[-n])
      }
      bands <- d |> mutate(run = cumsum(brk)) |>
        group_by(run) |>
        summarise(glab = first(glab), x = min(idx), xend = max(idx),
                  .groups = "drop") |>
        mutate(ymax = 0.44, ymin = ymax - bh, ymid = ymax - bh / 2)
      y_cursor <- min(bands$ymin)
    }
  }

  # Isolate count per column, for Reviewer 2. Sits immediately above the chip
  # rows -- there is no room between them and the tiles -- with the rotated
  # column names moved up to clear it.
  counts <- if (!COUNT_ROW || chip_counts) NULL else {
    ch <- count_h / tile_h
    top <- if (is.null(ani_df) && is.null(bands)) 0.44 else y_cursor - 0.03
    lab <- as.character(col_n); lab[1] <- str_c("n = ", lab[1])
    tibble(tip_label = factor(lv, levels = lv), n = lab, y = top - ch / 2)
  }
  n_band_rows <- if (!is.null(ani_df)) length(ani_rows)
                 else if (!is.null(bands)) 1 else 0
  label_y <- (if (!n_band_rows) 0.45 else y_cursor - 0.35) -
             (if (is.null(counts)) 0 else count_h / tile_h)
  # How much room the rotated names actually take, in inches: the longest line
  # of any of them, at the width one character of bold text occupies at this
  # point size (the same 0.56 factor the identity labels are measured with).
  #
  # With a hand-set label_h_in the leftover shows up twice: as a band of white
  # between the tree and the names, and -- because the y scale then has to fit
  # label_h/tile_h rows of reserve into a panel sized for the text -- as tiles
  # drawn smaller than tile_h. Measuring it removes both.
  text_h <- if (!label_fit) label_h_in else {
    lines <- unlist(str_split(cols$taxon, fixed("\n")))
    max(text_in(lines, collabel_pt)) + 0.08
  }
  # Everything between the top tile edge and the start of the names -- the chip
  # rows, the count row, the gaps -- already sits inside the data range, so with
  # label_fit the panel is sized from the data and only the text is added on
  # top. The constant path keeps its own arithmetic, which approximates the same
  # region from the heights it was given.
  label_h <- if (label_fit) (0.5 - label_y) * tile_h + text_h else
             label_h_in +
             (if (!n_band_rows) 0 else n_band_rows * (band_h + 0.06 * band_h)) +
             (if (is.null(counts)) 0 else count_h + 0.02)

  # Room on the right for the identity labels, in column widths, so the panel
  # and the saved canvas grow together and the labels cannot be clipped.
  ani_label_pt <- band_pt + 2
  right_pad <- if (is.null(ani_lab) || ani_legend) 0.5 else
    max(text_in(ani_lab$row_label, ani_label_pt, "plain")) / col_w + 0.9

  # Scale bar in the empty top-right of the tree panel, just under the root line.
  #
  # Coordinates are the tree's own, and there are two traps. layout_dendrogram()
  # is coord_flip() + scale_x_reverse(), so tree x (depth) becomes the VERTICAL
  # screen axis and tree y (tip index) the horizontal one -- and the reversal
  # means ggtree stores depth NEGATED: the root sits at x = 0 and the deepest tip
  # at x = -max_depth. Annotating at positive x, as this first did, puts the bar
  # outside the data range entirely, which both misplaces it and stretches the
  # panel so the tips stop lining up with their columns.
  root_x <- -max(node.depth.edgelength(tr))
  y_bar  <- Ntip(tr) - 0.4         # rightmost tips
  x0     <- root_x + 0.008         # just below the root line = top of the panel
  tree_p <- ggtree(tr) +
    annotate("segment", x = x0, xend = x0 + scale_len,
             y = y_bar, yend = y_bar, linewidth = 0.4) +
    annotate("segment", x = c(x0, x0 + scale_len),
             xend = c(x0, x0 + scale_len),
             y = y_bar - 0.16, yend = y_bar + 0.16, linewidth = 0.4) +
    annotate("text", x = x0 + scale_len / 2, y = y_bar + 0.62,
             label = format(scale_len, nsmall = 2),
             size = collabel_pt / .pt) +
    layout_dendrogram() +
    theme_tree() +
    theme(axis.text = element_blank(), axis.ticks = element_blank())

  # The tree panel spans the same x range as the tiles, so when the tiles make
  # room on the right for the identity labels the tree has to make the same
  # room or the tips stop lining up with their columns.
  if (right_pad > 0.5) {
    tree_p <- tree_p +
      scale_y_continuous(limits = c(0.5, n_col + right_pad), expand = c(0, 0))
  }

  # Support labels sit just above-left of each node, clear of the stem coming in
  # from the parent. Positions come from tree_p$data AFTER layout_dendrogram(),
  # so they are already in the flipped, negated coordinates the tree is drawn in.
  if (!is.null(support) && nrow(support)) {
    boot_df <- tree_p$data |>
      filter(!isTip) |>
      inner_join(support, by = "node")
    # Inside Dolichospermum several nodes sit a near-zero branch length apart, so
    # fixed offsets put labels on top of each other (95/50) and across branch
    # lines (69, 99). ggrepel separates them minimally -- nudged up-and-left of
    # the node first, then repelled -- and a white halo keeps a number legible
    # where it still crosses a branch. No leader segments: in a tree they would
    # read as extra branches. Seeded so the layout is reproducible. Falls back to
    # fixed offsets if ggrepel is unavailable.
    lab_args <- list(data = boot_df, mapping = aes(x = x, y = y, label = ufboot),
                     size = boot_pt / .pt, colour = "grey30",
                     inherit.aes = FALSE)
    lab_layer <- if (requireNamespace("ggrepel", quietly = TRUE)) {
      halo <- if (utils::packageVersion("ggrepel") >= "0.9.0") {
        list(bg.color = "white", bg.r = 0.12)
      } else list()
      do.call(ggrepel::geom_text_repel,
              c(lab_args, halo,
                list(nudge_x = -0.003, nudge_y = -0.28, direction = "both",
                     box.padding = 0.04, point.padding = 0, force = 0.6,
                     min.segment.length = Inf, max.overlaps = Inf,
                     seed = 20260910)))
    } else {
      do.call(geom_text, c(lab_args, list(hjust = 1.25, vjust = -0.35)))
    }
    tree_p <- tree_p + lab_layer
  }

  tiles_p <- ggplot(stacked, aes(x = tip_label, y = stack_row, fill = site_label)) +
    geom_text(data = cols,
              aes(x = tip_label, y = label_y, label = taxon, color = genus),
              angle = 90, hjust = 0, vjust = 0.5, fontface = "bold",
              size = collabel_pt / .pt, inherit.aes = FALSE,
              show.legend = FALSE) +
    scale_color_manual(values = darken(pal), limits = genera_shown,
                       guide = "none") +
    ggnewscale::new_scale_color() +
    (if (is.null(bands)) NULL else list(
       geom_rect(data = bands,
                 aes(xmin = x - 0.42, xmax = xend + 0.42,
                     ymin = ymin, ymax = ymax),
                 fill = BAND_FILL_97, inherit.aes = FALSE),
       geom_text(data = bands, aes(x = (x + xend) / 2, y = ymid, label = glab),
                 colour = BAND_INK_97, fontface = "bold",
                 size = band_pt / .pt, inherit.aes = FALSE))) +
    (if (is.null(counts)) NULL else
       geom_text(data = counts, aes(x = tip_label, y = y, label = n),
                 colour = "grey20", size = count_pt / .pt,
                 inherit.aes = FALSE)) +
    # With the purity outline off, the tiles in a stack share an edge and a
    # column reads as one solid block, so a white separator stands in.
    (if (purity) geom_tile(aes(color = mixture, linewidth = mixture))
     else geom_tile(color = "white", linewidth = 0.35)) +
    (if (!purity) NULL else list(
       scale_color_manual(values = c("single strain"         = "forestgreen",
                                     "single genus"          = "#7fbf7b",
                                     "insufficient evidence" = "grey65",
                                     "multiple species/ASVs" = "darkorange",
                                     "multiple genera"       = "red"),
                          na.value = "grey65", name = "Culture purity",
                          breaks = c("single strain", "single genus",
                                     "multiple species/ASVs",
                                     "multiple genera", "insufficient evidence"),
                          guide = guide_legend(
                            ncol = if (legend_bottom) 5 else 1, order = 2,
                            # The key is a tile like any other, so by default it
                            # comes out a dark square with a thin coloured edge
                            # that cannot be read at this size. White fill and a
                            # heavier edge make the outline the whole glyph,
                            # which is what the scale actually encodes.
                            override.aes = list(fill = "white", linewidth = 1.1))),
       scale_linewidth_manual(values = c("single strain" = 0.55,
                                         "single genus" = 0.55,
                                         "insufficient evidence" = 0.2,
                                         "multiple species/ASVs" = 0.8,
                                         "multiple genera" = 0.8),
                              na.value = 0.2, guide = "none"),
       ggnewscale::new_scale_color())) +
    ggtext::geom_richtext(aes(label = pub_label, color = name_color),
                          fill = NA, label.color = NA,
                          label.padding = unit(0, "pt"),
                          size = name_pt / .pt) +
    scale_color_identity() +
    scale_fill_manual(values = site_colors, name = "Source", drop = TRUE,
                      guide = guide_legend(
                        ncol = if (legend_bottom) 5 else 1, order = 1)) +
    # The identity chips come last so they can take a fill scale of their own.
    # Nothing they are drawn over sits at these y values, so layer order costs
    # nothing, and in exchange the greys can be named in a legend instead of in
    # a column of text off the right-hand end -- which set the figure's width
    # and left a wedge of white under it.
    (if (is.null(ani_df)) NULL else list(
       ggnewscale::new_scale_fill(),
       # 0.42 rather than the 0.38 the their-tree bands use: with the count
       # written into it the ~99% chip is ~11 characters wide and needs the
       # column. The 0.16-column gap left between chips still reads as a break.
       geom_rect(data = ani_df,
                 aes(xmin = x - 0.42, xmax = xend + 0.42,
                     ymin = ymin, ymax = ymax, fill = row_label),
                 inherit.aes = FALSE),
       # Reversed, so the legend reads top to bottom in the order the rows are
       # drawn: the loosest cut is the top row of chips and the tightest the
       # one sitting on the tiles.
       scale_fill_manual(values = ani_fills, name = "Identity",
                         breaks = rev(names(ani_fills)),
                         limits = rev(names(ani_fills)),
                         guide = if (!ani_legend) "none" else guide_legend(
                           ncol = if (legend_bottom) 4 else 1, order = 3)),
       geom_text(data = ani_df, aes(x = (x + xend) / 2, y = ymid, label = lab),
                 colour = ani_df$ink, fontface = "bold",
                 size = band_pt / .pt, inherit.aes = FALSE),
       (if (ani_legend) NULL else
          geom_text(data = ani_lab,
                    aes(x = n_col + 0.65, y = ymid, label = row_label),
                    hjust = 0, colour = "grey20",
                    size = ani_label_pt / .pt, inherit.aes = FALSE)))) +
    scale_x_discrete(drop = FALSE,
                     expand = expansion(add = c(0.5, right_pad))) +
    scale_y_reverse(expand = expansion(
                      add = c(0.5, (if (label_fit) text_h else label_h) / tile_h))) +
    labs(x = NULL, y = NULL) +
    theme_minimal() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          panel.grid = element_blank(),
          # Guides are not collected: the legends belong to this panel, and
          # collecting them would hand placement to patchwork, which can only
          # put them outside the plots.
          #
          # Inside the panel by default, which works on a figure with a deep
          # empty corner. On a full-width figure there is no corner big enough
          # and the legends land on top of the tiles, so they go under the
          # panel instead, between the figure and the key.
          legend.position = if (legend_bottom) "bottom" else "inside",
          legend.position.inside = legend_xy,
          # Side by side even inside the panel: stacked, the two of them were
          # nine rows tall and filled the hole they sit in top to bottom. Each
          # keeps its own entries in a column, so this is wider by about an
          # inch and half the height.
          legend.box = "horizontal",
          legend.justification = if (legend_bottom) "left" else c(0, 0),
          legend.background = element_rect(fill = "white", colour = NA),
          legend.title = element_text(size = legend_pt + 1),
          legend.text  = element_text(size = legend_pt),
          legend.key.size = unit(legend_pt + 3, "pt"),
          legend.margin = margin(2, 5, 2, 2),
          legend.spacing.y = unit(3, "pt"),
          legend.spacing.x = unit(8, "pt"))

  # The superscript key as a strip under the figure rather than a box inside it:
  # it is a footnote, it has to sit at a fixed point size, and nothing in the
  # panel can then collide with it.
  legend_h <- if (legend_bottom) 0.45 else 0
  # The marks and their key are separable: a figure that will be dropped into a
  # manuscript with a caption carries the superscripts but explains them in the
  # caption, so the strip would be saying it twice.
  draw_key <- marks && key
  key_h <- if (!draw_key) 0 else PUB_KEY_H
  key_p <- if (!draw_key) NULL else
    ggplot() +
    ggtext::geom_richtext(aes(x = 0, y = 0.5, label = pub_mark_key()),
                          hjust = 0, vjust = 0.5, fill = NA, label.color = NA,
                          label.padding = unit(0, "pt"), lineheight = 1.5,
                          size = key_pt / .pt, colour = "grey15") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void()

  p <- if (is.null(key_p)) {
    tree_p / tiles_p +
      plot_layout(heights = c(tree_h, label_h + ms * tile_h + legend_h))
  } else {
    tree_p / tiles_p / key_p +
      plot_layout(heights = c(tree_h, label_h + ms * tile_h + legend_h, key_h))
  }
  p <- p & theme(plot.margin = margin(2, 2, 2, 2))
  print(p)

  w <- (n_col + right_pad - 0.5) * col_w + 0.15
  h <- tree_h + label_h + ms * tile_h + legend_h + key_h + 0.15
  # The default pdf device cannot encode the dagger marks -- it drops them with
  # a "conversion failure in mbcsToSbcs" warning -- so a figure carrying them is
  # written through cairo, which embeds the glyphs.
  ggsave(file.path(FIG_DIR, str_glue("culture_origin_stacked{suffix}.pdf")),
         width = w, height = h, limitsize = FALSE,
         device = if (is.null(device) && marks) cairo_pdf else device)
  cat(sprintf("  %s: %.2f x %.2f in, %d columns, %d deep\n",
              suffix, w, h, n_col, ms))
}

# ── Publication version of the focus figure ─────────────────────────────────
# Same cultures, same clade columns, and the same tree as
# culture_origin_stacked_clades_traitsOnly_focus.pdf, drawn in the printed
# figure's idiom: one name per tile at a fixed point size, the method line
# replaced by two superscript marks with a key at the foot, and the identity
# cuts drawn as labelled chip rows so a reader can see which rows mean what
# without the caption.
#
# The column order is recomputed here exactly as the renderer does it, because
# the identity rows have to be built against the columns they will be drawn
# over.
focus_lv <- stacked_focus |>
  distinct(tip_label, plot_order) |> arrange(plot_order) |> pull(tip_label)

# Two versions, identical but for the key strip: the standalone one explains its
# own symbols, the other leaves that to a manuscript caption.
#
# Nothing here narrows the columns, which is the obvious way to make a 20-column
# figure smaller. It cannot be done: a tile carries a culture name of up to 8
# characters plus two superscripts at 7.5 pt, which needs ~0.54 in, and a tile is
# 0.9 of a column. 0.62 in is already the narrowest column that fits the names
# without shrinking them, so the space has to come out of the height instead --
# the legend moved inside the panel, and a tree panel trimmed to what the
# dendrogram actually uses.
walk(c(TRUE, FALSE), \(with_key) {
  save_stacked_pub(
    stacked_focus, focus_tree,
    if (with_key) "_clades_traitsOnly_focus_pub"
    else "_clades_traitsOnly_focus_pub_noKey",
    support  = clade_tree_support(focus_tree),
    ani_rows = pub_ani_rows(focus_lv),
    marks = TRUE, key = with_key, purity = FALSE,
    wrap_taxon = TRUE, label_fit = TRUE, chip_counts = TRUE,
    ani_legend = TRUE,
    # Sized up from the their-tree figure's defaults: that one is a 14-column
    # figure meant to sit in a single column, this one is 20 columns and 12 deep
    # and is read across a page, so the type can be half again as large.
    col_w = 0.62, tile_h = 0.20, tree_h = 1.30, label_h_in = 1.90,
    # 8 pt, not the 9 the legends had when they sat under the figure: inside,
    # the two of them have to fit between the bottom of the single-culture
    # columns and the foot of the panel, which is eleven tile rows.
    name_pt = 7.5, collabel_pt = 7.5, legend_pt = 8.0,
    band_pt = 5.2, count_pt = 5.8, boot_pt = 6.5,
    band_h = 0.15, count_h = 0.12, key_pt = 7.5,
    # In the panel, stacked, in the block of empty rows under the four
    # single-culture columns (a19-a24) -- the one hole in this figure big enough
    # to hold it. Out of the panel it costs half an inch of page for five lines.
    legend_bottom = FALSE, legend_xy = c(0.205, 0.02))
})


# ── Mirror image: columns are the collaborator's groups, not our sequences ────
# Every figure above puts a culture where ITS OWN sequence falls and prints the
# collaborator's group_species_final call inside the tile. This inverts that:
# each group_species_final value names a GTDB species, so the column a culture
# sits in is that species' GTDB SSU reference, and the tile carries the clade
# our sequence actually resolved to. Read side by side with
# culture_origin_stacked_clades_traitsOnly_focus_CarolGroups.pdf, a culture that
# changes column is one where the two calls disagree.
#
# The tree is built by the carol_group_* Snakemake rules rather than pruned out of
# the main tree: Planktothrix_agardhii and Dolichospermum_sp017355425 were never
# the best hit for any of our samples, so they have no tip in the main
# alignment, and folding them onto their nearest neighbour there would have
# erased two of the collaborator's groups.
group_tree_file <- "results/carol_group_tree/carol_group_refs.treefile"
group_boot_file <- "results/carol_group_tree/carol_group_refs.ufboot"
group_refs_file <- "results/carol_group_tree/group_refs.tsv"

group_ref_tree <- root_on_outgroup(read.tree(group_tree_file))

# group_refs.tsv leaves `ref` empty for any species with no r207 entry;
# extra_refs.tsv fills those in -- either a verified SSU from a later GTDB
# release, or, where GTDB has no usable 16S at all, our own variant-called
# consensus for one of the cultures assigned to that group.
extra_refs_file <- "results/carol_group_tree/extra_refs.tsv"
extra_refs <- if (file.exists(extra_refs_file)) {
  read_tsv(extra_refs_file, show_col_types = FALSE) |>
    select(group_species_final, extra_ref = ref, match_type)
} else {
  tibble(group_species_final = character(), extra_ref = character(),
         match_type = character())
}

group_refs <- read_tsv(group_refs_file, show_col_types = FALSE) |>
  select(-any_of("match_type")) |>
  left_join(extra_refs, by = "group_species_final") |>
  mutate(ref = coalesce(ref, extra_ref)) |>
  filter(!is.na(ref)) |>
  mutate(tree_label = iqtree_label(ref),
         accession  = str_extract(ref, "(?<=\\()[^)]+(?=\\))"),
         # The bracketed suffix is stripped when the column is labelled, so the
         # reader sees the group name and the accession stays in the table.
         tip_label  = str_c(str_replace_all(group_species_final, "_", " "),
                            " [", accession, "]"))

# Same cultures as the focus figure, so the two are directly comparable: trait
# measured, focus taxa, no Lake Victoria.
their_placements <- stacked_focus |>
  distinct(culture_name, tile_name, isolate_name, lake, site_label, traits,
           in_analysis, traits_any, mixture, our_clade = tip_label) |>
  mutate(key = normalise_culture(culture_name)) |>
  left_join(their_groups, by = "key") |>
  left_join(group_refs |> select(their_group = group_species_final,
                                 tip_label, tree_label),
            by = "their_group")

unplaced <- their_placements |> filter(is.na(tip_label))
cat(sprintf("their-tree figure: %d of %d focus cultures placed on a group reference\n",
            sum(!is.na(their_placements$tip_label)), nrow(their_placements)))
if (nrow(unplaced) > 0) {
  cat("not placeable:\n")
  unplaced |> count(their_group) |>
    pwalk(\(their_group, n) cat(sprintf("   - %s: %d culture(s)\n",
                                        replace_na(their_group, "no group call"), n)))
}

disp_labels <- group_refs$tree_label[group_refs$tip_label %in%
                                    their_placements$tip_label]
group_tree  <- keep.tip(group_ref_tree, disp_labels)

# ── Bootstrap support for exactly the tree drawn ────────────────────────────
# IQ-TREE's own node labels score splits of the FULL tree (all 20 groups plus
# the outgroup). Pruning to the groups on this figure, and re-rooting, means a
# node can end up representing a different split from the one its label scored.
# So each of the 1000 bootstrap trees is pruned to the same displayed taxa and
# the support for each displayed split is counted directly. Validated against
# IQ-TREE on the unpruned tree: 32 of 33 nodes identical, the other off by 1
# (rounding).
boot_pruned <- lapply(read.tree(group_boot_file), keep.tip, tip = disp_labels)
class(boot_pruned) <- "multiPhylo"
group_support <- tibble(
    node   = Ntip(group_tree) + seq_len(group_tree$Nnode),
    ufboot = round(prop.clades(group_tree, boot_pruned, rooted = FALSE) /
                   length(boot_pruned) * 100))

# The root carries no label, and its two children split the taxa the same way
# (unrooted, they are one edge), so that value is shown once -- on the smaller
# side -- rather than twice.
root_node <- Ntip(group_tree) + 1
root_kids <- group_tree$edge[group_tree$edge[, 1] == root_node, 2]
dup_node  <- if (length(root_kids) == 2 && all(root_kids > Ntip(group_tree))) {
  root_kids[which.max(map_int(root_kids, \(k) Ntip(extract.clade(group_tree, k))))]
} else integer()
group_support <- group_support |>
  filter(node != root_node, !node %in% dup_node, !is.na(ufboot),
         ufboot >= PUB_BOOT_MIN)
cat(sprintf("bootstrap labels: %d nodes, UFBoot %s\n", nrow(group_support),
            str_c(sort(group_support$ufboot, decreasing = TRUE), collapse = " ")))

group_tree$tip.label <- group_refs$tip_label[match(group_tree$tip.label,
                                                   group_refs$tree_label)]

group_order <- ggtree(group_tree)$data |> filter(isTip) |> arrange(y) |>
  transmute(tip_label = label, plot_order = row_number())

stacked_their <- their_placements |>
  filter(!is.na(tip_label)) |>
  inner_join(group_order, by = "tip_label") |>
  # Second line is OUR clade call, abbreviated the same way their group was in
  # the mirror figure. The clade id is dropped: the taxon is what is being
  # compared, and the id is in culture_stacked_layout.tsv.
  mutate(second_line = abbrev_taxon(str_squish(str_remove(our_clade, "\\s*\\[[^]]+\\]$"))),
         tile_label = str_c(
           str_c("<span style='font-size:6pt'>**", culture_name, "**</span>"),
           "<br><span style='font-size:3.4pt;color:#404040'>", second_line, "</span>")) |>
  group_by(tip_label, site_label) |>
  mutate(site_traits = sum(traits_any)) |>
  ungroup() |>
  arrange(plot_order, desc(site_traits), site_label, culture_name) |>
  group_by(tip_label) |>
  mutate(stack_row = row_number()) |>
  ungroup()

# Rendered for print: no purity outlines, no resolution/clade second line, no
# caption, and a genus legend holding only the genera on the plot. The details
# that were dropped all live in culture_placements_by_their_group.tsv, and the
# caveats that were in the caption belong in the manuscript legend:
#   * Microcystis aeruginosa complex is not a GTDB species and is drawn at the
#     nominal M. aeruginosa reference.
#   * Dolichospermum sp001672075 and sp046070105 have no SSU entry in r207 (nor
#     r226), so the four cultures assigned to them cannot be placed here.
# Which of our ~97% groups does each of their columns draw on? Summarised here
# rather than inside save_stacked_pub because only this figure has an our_clade
# to map from.
pub_groups <- if (is.null(GROUP97)) NULL else {
  stacked_their |>
    mutate(g = unname(GROUP97[our_clade])) |>
    group_by(tip_label) |>
    summarise(glab   = str_c(GROUP97_TAG, str_c(sort(unique(g)), collapse = "/")),
              single = n_distinct(g) == 1, .groups = "drop")
}
if (!is.null(pub_groups)) {
  mixed <- pub_groups |> filter(!single)
  cat(sprintf("their-tree figure: %d of %d columns sit in one ~97%% group\n",
              sum(pub_groups$single), nrow(pub_groups)))
  if (nrow(mixed)) {
    mixed |> pwalk(\(tip_label, glab, ...)
                   cat(sprintf("   %-34s %s\n",
                               str_remove(tip_label, "\\s*\\[[^]]+\\]$"), glab)))
  }
}

save_stacked_pub(stacked_their, group_tree,
                 "_theirTree_traitsOnly_focus_CarolGroups",
                 support = group_support, col_groups = pub_groups)

write_tsv(
  stacked_their |> arrange(plot_order, stack_row) |>
    select(their_group, tip_label, stack_row, culture_name, isolate_name,
           lake, site_label, traits, in_analysis,
           mixture, our_clade),
  PLACEMENTS_TSV)

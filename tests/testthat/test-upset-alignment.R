# richUpset() lays out the set-size bars, the intersection bars and the dot
# matrix as three separate panels, so whether they line up is only known once
# the figure is drawn. These tests read the drawn positions back from the device.

# Device position (inches) and colour of every rectangle and plotting symbol
# that drawing `grob` puts on the page. Walks the grob tree as grid.draw() does.
.upset_marks <- function(grob) {
  rects <- list()
  points <- list()
  hex <- function(col) grDevices::rgb(t(grDevices::col2rgb(col)), maxColorValue = 255)
  # A rectangle's x/y is its justification point; this shifts it to the centre.
  to_centre <- function(just) {
    if (any(c("left", "bottom") %in% just)) 0.5
    else if (any(c("right", "top") %in% just)) -0.5
    else 0
  }
  walk <- function(g) {
    g <- grid::makeContext(g)
    depth <- 0
    if (!is.null(g$gp)) {
      grid::pushViewport(grid::viewport(gp = g$gp))
      depth <- 1
    }
    if (inherits(g$vp, "vpPath")) {
      depth <- depth + grid::downViewport(g$vp)
    } else if (!is.null(g$vp)) {
      grid::pushViewport(g$vp)
      depth <- depth + grid::depth(g$vp)
    }
    g <- grid::makeContent(g)
    if (inherits(g, "gTree")) {
      if (!is.null(g$childrenvp)) {
        grid::pushViewport(g$childrenvp)
        grid::upViewport(grid::depth(g$childrenvp))
      }
      for (child in g$childrenOrder) walk(g$children[[child]])
    } else if (inherits(g, "rect")) {
      at <- grid::deviceLoc(g$x, g$y, valueOnly = TRUE)
      width <- grid::convertWidth(g$width, "inches", valueOnly = TRUE)
      height <- grid::convertHeight(g$height, "inches", valueOnly = TRUE)
      fill <- if (is.null(g$gp$fill)) NA else g$gp$fill
      rects[[length(rects) + 1]] <<- data.frame(
        x = at$x + to_centre(setdiff(g$just, c("top", "bottom"))) * width,
        y = at$y + to_centre(setdiff(g$just, c("left", "right"))) * height,
        colour = ifelse(is.na(fill), NA, hex(fill)))
    } else if (inherits(g, "points")) {
      at <- grid::deviceLoc(g$x, g$y, valueOnly = TRUE)
      points[[length(points) + 1]] <<- data.frame(x = at$x, y = at$y, colour = hex(g$gp$col))
    }
    if (depth > 0) grid::upViewport(depth)
  }
  walk(grob)
  list(rects = do.call(rbind, rects), points = do.call(rbind, points))
}

test_that("richUpset set-size bars sit on their matrix rows and intersection bars on their dot columns", {
  # Catches: a layout change that sizes one of the three panels on its own, so a
  # set-size bar or an intersection bar no longer points at its own dots.
  # Three sets with all seven intersections.
  sets <- list(
    A = c("a1", "a2", "a3", "a4", "ab1", "ab2", "ac1", "abc1"),
    B = c("b1", "b2", "b3", "ab1", "ab2", "bc1", "abc1"),
    C = c("c1", "c2", "ac1", "bc1", "abc1")
  )
  set_colours <- c("#FF0000", "#00AA00", "#0000FF")
  bar_colour <- "#123456"
  tolerance <- 0.01  # inches

  opened <- tryCatch({
    grDevices::pdf(NULL, width = 10, height = 6)
    TRUE
  }, error = function(e) FALSE)
  skip_if_not(opened, "no graphics device can be opened")
  on.exit(grDevices::dev.off(), add = TRUE)

  p <- richUpset(sets, mycol = set_colours, main.bar.color = bar_colour)
  marks <- .upset_marks(ggplot2::ggplotGrob(p))

  # Set-size bars carry their set's colour, as do that set's active matrix dots.
  set_bars <- marks$rects[marks$rects$colour %in% set_colours, ]
  set_bars <- set_bars[match(set_colours, set_bars$colour), ]
  active <- marks$points[marks$points$colour %in% set_colours, ]
  rows <- vapply(set_colours, function(col) mean(active$y[active$colour == col]), numeric(1))
  bars <- sort(marks$rects$x[which(marks$rects$colour == bar_colour)])
  columns <- sort(unique(round(marks$points$x, 6)))

  # All marks were found; otherwise the offsets below would compare nothing.
  expect_equal(sum(marks$rects$colour %in% set_colours), 3)
  expect_length(bars, 7)
  expect_length(columns, 7)

  row_offset <- max(abs(set_bars$y - rows))
  expect_true(row_offset <= tolerance,
    info = sprintf("set-size bars are %.4f in off their matrix rows", row_offset))
  column_offset <- max(abs(bars - columns))
  expect_true(column_offset <= tolerance,
    info = sprintf("intersection bars are %.4f in off their dot columns", column_offset))
})

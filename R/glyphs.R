.nucleotide_colors <- function() {
    c(A = "#2E8B57", C = "#2878B5", G = "#E69F00", T = "#D64B40", N = "#777777")
}

.glyph_cache <- new.env(parent = emptyenv())

.draw_track_left_boundary <- function(color = "#222222", width = 0.7,
                                      inset = 0.06) {
    grid::grid.lines(
        x = grid::unit(c(0, 0), "npc"),
        y = grid::unit(c(inset, 1 - inset), "npc"),
        gp = grid::gpar(col = color, lwd = width)
    )
    invisible(NULL)
}

.viewport_label_layout <- function(midpoint, xscale, edgeFraction = 0.12,
                                   insetFraction = 0.005) {
    xscale <- as.numeric(xscale)
    span <- if (length(xscale) == 2L) diff(xscale) else NA_real_
    if (!is.finite(span) || span == 0) {
        return(list(x = as.numeric(midpoint),
                    just = rep.int("center", length(midpoint))))
    }
    fraction <- (as.numeric(midpoint) - xscale[1L]) / span
    justification <- ifelse(
        fraction <= edgeFraction, "left",
        ifelse(fraction >= 1 - edgeFraction, "right", "center")
    )
    fraction <- pmin(pmax(fraction, insetFraction), 1 - insetFraction)
    list(x = xscale[1L] + fraction * span, just = justification)
}

.validate_track_boundary <- function(show, color, width, inset) {
    .validate_flag(show, "showBoundary")
    .validate_color(color, "boundaryColor")
    .validate_scalar_number(
        width, "boundaryWidth", minimum = 0, minimumInclusive = FALSE
    )
    .validate_scalar_number(
        inset, "boundaryInset", minimum = 0, maximum = 0.5,
        maximumInclusive = FALSE
    )
    invisible(NULL)
}

.load_glyph_font <- function(font = "roboto_medium") {
    if (!is.character(font) || length(font) != 1L || is.na(font) || !nzchar(font)) {
        stop("`font` must be one non-empty font name.", call. = FALSE)
    }
    if (exists(font, envir = .glyph_cache, inherits = FALSE)) {
        return(get(font, envir = .glyph_cache, inherits = FALSE))
    }
    if (exists(".default_glyph_fonts", inherits = TRUE) &&
        font %in% names(.default_glyph_fonts)) {
        glyphs <- .default_glyph_fonts[[font]]
        assign(font, glyphs, envir = .glyph_cache)
        return(glyphs)
    }
    if (!requireNamespace("ggseqlogo", quietly = TRUE)) {
        stop("Package `ggseqlogo` is required for font `", font,
             "`. The default font `roboto_medium` is bundled and works without `ggseqlogo`.",
             call. = FALSE)
    }
    available <- ggseqlogo::list_fonts(FALSE)
    if (!font %in% available) {
        stop("Unknown ggseqlogo font `", font, "`. Available fonts: ",
             paste(available, collapse = ", "), call. = FALSE)
    }
    path <- system.file("extdata", paste0(font, ".font"), package = "ggseqlogo")
    if (!nzchar(path)) stop("Could not locate ggseqlogo font `", font, "`.", call. = FALSE)
    dat <- readRDS(path)
    required_cols <- c("letter", "order", "x", "y")
    if (!is.data.frame(dat) || !all(required_cols %in% names(dat))) {
        stop("Unexpected ggseqlogo font format for `", font, "`.", call. = FALSE)
    }
    dat <- dat[dat$letter %in% c("A", "C", "G", "T", "N"), , drop = FALSE]
    glyphs <- split(dat[order(dat$letter, dat$order), c("x", "y")], dat$letter)
    assign(font, glyphs, envir = .glyph_cache)
    glyphs
}

.validate_colors <- function(colors) {
    if (!is.character(colors) || is.null(names(colors)) ||
        !all(c("A", "C", "G", "T") %in% names(colors)) ||
        anyDuplicated(names(colors))) {
        stop("`colors` must be a named vector containing A, C, G, and T.", call. = FALSE)
    }
    if (!"N" %in% names(colors)) {
        colors <- c(colors, N = "#777777")
    }
    .validate_color_vector(colors, "colors", minimumLength = 5L)
    colors
}

.draw_letter_glyph <- function(base, xleft, xright, ybottom, ytop, color,
                               alpha = 1, xpad = 0.04, ypad = 0,
                               font = "roboto_medium", borderColor = NA,
                               borderWidth = 0.6, reverseX = FALSE) {
    if (!is.finite(ybottom) || !is.finite(ytop) || identical(ybottom, ytop)) {
        return(invisible(NULL))
    }
    base <- toupper(base)
    glyphs <- .load_glyph_font(font)
    if (!base %in% names(glyphs)) {
        grid::grid.rect(
            x = grid::unit((xleft + xright) / 2, "native"),
            y = grid::unit((ybottom + ytop) / 2, "native"),
            width = grid::unit(abs(xright - xleft) * (1 - 2 * xpad), "native"),
            height = grid::unit(abs(ytop - ybottom) * (1 - 2 * ypad), "native"),
            gp = grid::gpar(
                fill = grDevices::adjustcolor(color, alpha.f = alpha),
                col = if (is.na(borderColor)) NA else
                    grDevices::adjustcolor(borderColor, alpha.f = alpha),
                lwd = borderWidth
            )
        )
        return(invisible(NULL))
    }

    dx <- xright - xleft
    dy <- ytop - ybottom
    glyph <- glyphs[[base]]
    gx <- if (isTRUE(reverseX)) 1 - glyph$x else glyph$x
    xx <- xleft + dx * (xpad + gx * (1 - 2 * xpad))
    yy <- ybottom + dy * (ypad + glyph$y * (1 - 2 * ypad))
    grid::grid.path(
        x = grid::unit(xx, "native"), y = grid::unit(yy, "native"),
        rule = "evenodd",
        gp = grid::gpar(
            fill = grDevices::adjustcolor(color, alpha.f = alpha),
            col = if (is.na(borderColor)) NA else
                grDevices::adjustcolor(borderColor, alpha.f = alpha),
            lwd = borderWidth
        )
    )
    invisible(NULL)
}

.complement_bases <- function(x) {
    map <- c(A = "T", C = "G", G = "C", T = "A", N = "N")
    out <- unname(map[toupper(x)])
    out[is.na(out)] <- "N"
    out
}

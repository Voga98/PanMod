panmod_palette <- function(name = NULL) {
  themes <- list(
    lagoon = list(
      diverging = c("#11727C", "#F9F6EE", "#C05058"),
      sequential = c("#EDF2F2", "#82C4BC", "#218489", "#093A59"),
      groups = c("#18847F", "#CC8029", "#7963A5", "#C45365", "#416B99", "#779842",
                 "#9B6452", "#607B88", "#C67B9C", "#B19630")
    ),
    iris = list(
      diverging = c("#5B4B9C", "#FBF7F2", "#C55729"),
      sequential = c("#F1EDF6", "#C6ACDA", "#8A65BA", "#3C276E"),
      groups = c("#7554A7", "#D48238", "#1B8990", "#C05D84", "#4B71AF", "#739B53",
                 "#AD7661", "#9F8CC8", "#B39D40", "#597581")
    ),
    cobalt = list(
      diverging = c("#2E5B9C", "#F7F7F2", "#AD467D"),
      sequential = c("#EBF1F8", "#99BCE2", "#416DB0", "#192F65"),
      groups = c("#3768A8", "#CF764D", "#259183", "#A95587", "#8969B6", "#81A24E",
                 "#AB5F67", "#678695", "#D29F39", "#6E73A5")
    ),
    forest = list(
      diverging = c("#217F68", "#FBF6E5", "#A7553B"),
      sequential = c("#F0F1E6", "#ADCA9B", "#528A67", "#1C503F"),
      groups = c("#287E65", "#BC7E39", "#765E9B", "#B45257", "#3C7797", "#AD9340",
                 "#7E5B4F", "#A96F8E", "#6F9053", "#547D84")
    )
  )
  if (is.null(name)) return(names(themes))
  if (!is.character(name) || length(name) != 1L || !name %in% names(themes)) {
    stop("Choose a palette from panmod_palette().", call. = FALSE)
  }
  themes[[name]]
}

resolve_palette <- function(palette) {
  if (is.character(palette)) return(panmod_palette(palette))
  default <- panmod_palette("lagoon")
  if (!is.list(palette) || (length(palette) && is.null(names(palette))) ||
      anyDuplicated(names(palette)) || !all(names(palette) %in% names(default))) {
    stop("Use a palette name or a list with diverging, sequential, and/or groups colours.", call. = FALSE)
  }
  for (key in names(palette)) {
    colours <- palette[[key]]
    minimum <- c(diverging = 3L, sequential = 2L, groups = 1L)[key]
    if (!is.character(colours) || length(colours) < minimum || anyNA(colours) ||
        (key == "diverging" && length(colours) != 3L) ||
        (key == "groups" && !is.null(names(colours)) &&
         (anyNA(names(colours)) || any(!nzchar(names(colours))) || anyDuplicated(names(colours))))) {
      stop("Invalid ", key, " palette. See ?panmod_palette.", call. = FALSE)
    }
    tryCatch(grDevices::col2rgb(colours), error = function(e) {
      stop("Invalid R colour in palette field ", key, ".", call. = FALSE)
    })
    default[[key]] <- colours
  }
  default
}

group_colours <- function(groups, palette) {
  values <- palette$groups
  if (!is.null(names(values))) {
    fallback <- group_colours(groups, panmod_palette("lagoon"))
    shared <- intersect(groups, names(values))
    fallback[shared] <- values[shared]
    return(fallback)
  }
  extra <- max(0L, length(groups) - length(values))
  if (extra) values <- c(values, grDevices::hcl.colors(extra, "Dark 3"))
  stats::setNames(values[seq_along(groups)], groups)
}

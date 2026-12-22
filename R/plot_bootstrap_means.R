# Draw one domain and component, using additional pages for long feature lists.
plot_bootstrap_means = function(d, file, block_labels) {
  d = d[order(-abs(d$boot_mean), d$feature), , drop = FALSE]
  page_size = 40L
  page_count = ceiling(nrow(d) / page_size)
  width = 12
  height = max(4.7, 2.2 + 0.24 * min(nrow(d), page_size))
  device_args = list(file = file, width = width, height = height, onefile = TRUE,
    paper = "special", family = "Helvetica", pointsize = 11, useDingbats = FALSE,
    title = paste("PLEXUS bootstrap mean weights", d$component[1L], d$block[1L]))
  # Newer R versions can omit clock-dependent PDF metadata. No RNG is consumed.
  if ("timestamp" %in% names(formals(grDevices::pdf))) device_args$timestamp <- FALSE
  if ("producer" %in% names(formals(grDevices::pdf))) device_args$producer <- FALSE
  do.call(grDevices::pdf, device_args)
  on.exit(grDevices::dev.off(), add = TRUE)
  extent = range(c(0, d$boot_mean, d$ci_lower, d$ci_upper))
  span = diff(extent)
  if (span <= 0) span <- 1
  limits = extent + c(-1, 1) * span * 0.06
  for (page in seq_len(page_count)) {
    first = (page - 1L) * page_size + 1L
    last = min(page * page_size, nrow(d))
    part = d[first:last, , drop = FALSE]
    labels = sprintf("%s  [f=%.3f]", part$feature, part$freq)
    margin_left = min(31, max(12, ceiling(max(nchar(labels)) * 0.43)))
    graphics::par(mar = c(6, margin_left, 4.5, 1), las = 1, xaxs = "i")
    yy = rev(seq_len(nrow(part)))
    component_label = paste0("LV", as.integer(sub("LC_", "", part$component[1L])))
    graphics::plot(NA, xlim = limits, ylim = c(0.4, nrow(part) + 0.6),
      xlab = "Sign-oriented bootstrap mean weight", ylab = "", yaxt = "n",
      main = paste(block_labels[[part$block[1L]]], component_label, sep = " - "),
      cex.main = 1.05, cex.axis = 0.85)
    graphics::abline(v = 0, col = "grey50", lty = 2)
    bar_half_height = if (nrow(part) == 1L) 0.12 else 0.3
    graphics::rect(pmin(0, part$boot_mean), yy - bar_half_height,
      pmax(0, part$boot_mean), yy + bar_half_height,
      col = ifelse(part$boot_mean >= 0, "#3E6A91", "#C27A41"), border = NA)
    graphics::segments(part$ci_lower, yy, part$ci_upper, yy, col = "#343434", lwd = 0.8)
    graphics::segments(part$ci_lower, yy - 0.1, part$ci_lower, yy + 0.1, col = "#343434")
    graphics::segments(part$ci_upper, yy - 0.1, part$ci_upper, yy + 0.1, col = "#343434")
    graphics::points(part$boot_mean, yy, pch = 16, cex = 0.45)
    graphics::axis(2, at = yy, labels = labels, tick = FALSE, cex.axis = 0.73)
    graphics::mtext(sprintf("Frequency >= 0.50; features %d-%d of %d; page %d of %d",
      first, last, nrow(d), page, page_count), side = 3, line = 0.5, cex = 0.78)
    graphics::mtext("Bars: bootstrap means. Lines: 95% percentile intervals. f: bootstrap selection frequency.",
      side = 1, line = 4.6, cex = 0.7)
  }
  list(pages = page_count, width = width, height = height)
}

# A plot draws without warnings.
expect_draws <- function(plot_object) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_warning(ggplot2::ggplotGrob(plot_object))
}

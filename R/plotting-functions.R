#' Plot Stock Status
#' 
#' Creates a plot showing stock status over time
#' 
#' @param data Stock data
#' @param x Column name for x-axis (default: "year")
#' @param y Column name for y-axis (default: "stock")
#' @param group Column name for grouping (default: ".id")
#' @return ggplot object
#' @export
plotStockStatus <- function(data, x = "year", y = "stock", group = ".id") {
  
  gplot(data, ggplot2::aes_string(x = x, y = y, color = group)) +
    geom_line() +
    geom_point() +
    theme_minimal() +
    labs(title = "Stock Status Over Time",
                   x = "Year",
                   y = "Stock Size")
}

#' Plot Fishing Mortality
#' 
#' Creates a plot showing fishing mortality over time
#' 
#' @param data Stock data
#' @param x Column name for x-axis (default: "year")
#' @param y Column name for y-axis (default: "f")
#' @param group Column name for grouping (default: ".id")
#' @return ggplot object
#' @export
plotFishingMortality <- function(data, x = "year", y = "f", group = ".id") {
  
  ggplot(data, ggplot2::aes_string(x = x, y = y, color = group)) +
    geom_line() +
    geom_point() +
    theme_minimal() +
    labs(title = "Fishing Mortality Over Time",
                   x = "Year",
                   y = "Fishing Mortality (F)")
}

#' Plot Management Plan Statistics
#' 
#' Creates a stacked area plot showing management plan statistics
#' 
#' @param managementPlanStats Management plan statistics data
#' @return ggplot object
#' @export
plotManagementPlanStats <- function(managementPlanStats) {
  
  ggplot(managementPlanStats, ggplot2::aes(x = year, ymin = ymin, ymax = ymax, fill = Status)) +
    geom_ribbon(alpha = 0.7) +
    theme_minimal() +
    labs(title = "Management Plan Statistics",
          x = "Year",
          y = "Proportion of Stocks",
          fill = "Status") +
    scale_fill_brewer(palette = "Set2")
}

#' Plot Benchmark Reference Points
#' 
#' Creates a plot showing benchmark reference points
#' 
#' @param benchmarkData Benchmark data
#' @return ggplot object
#' @export
plotBenchmarks <- function(benchmarkData) {
  
  ggplot(benchmarkData, ggplot2::aes(x = rfpt, y = Value, fill = grp)) +
    geom_bar(stat = "identity", position = "dodge") +
    theme_minimal() +
    labs(title = "Benchmark Reference Points",
          x = "Reference Point",
          y = "Value",
          fill = "Group") +
    theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

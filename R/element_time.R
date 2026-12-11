# Time plot elements
element_time_background <- function(x_max = 48, x_breaks = 12, y_min = -1, y_max = 1, bg_1 = "#fcfce3", bg_2 = "#7f7f7f"){
  list(
    annotate("rect", xmin = seq.int(0, x_max, by = x_breaks), xmax = c(seq.int(x_breaks, x_max, by = x_breaks),Inf),
                  ymin = y_min, ymax = y_max, fill = c(bg_1, bg_2, bg_1, bg_2, bg_1)),
    annotate("segment", x = c(12, 24, 36, 48), y = y_min, yend = y_max,
                  linetype = 2, linewidth = 0.8, color = "black"),
    annotate("segment", x = 0, y = 0, xend = x_max, linetype = 2, linewidth = 0.8, color = "black")
  )
}
element_time_background_unscaled <- function(x_max = 48, x_breaks = 12, y_min = -1, y_max = 1, bg_1 = "#fcfce3", bg_2 = "#7f7f7f"){
  list(
    annotate("rect", xmin = seq.int(0, x_max, by = x_breaks), xmax = c(seq.int(x_breaks, x_max, by = x_breaks),Inf),
                  ymin = y_min, ymax = y_max, fill = c(bg_1, bg_2, bg_1, bg_2, bg_1)),
    annotate("segment", x = c(12, 24, 36, 48), y = y_min, yend = y_max,
                  linetype = 2, linewidth = 0.8, color = "black")
  )
}

element_time_spread <- function(set_alpha = 0.9){
  list(
    geom_ribbon(aes(ymin = spread_lower,
                    ymax = spread_upper),
                color = NA,
                alpha = set_alpha
    ),
    scale_fill_identity()
  )
}

element_time_line <- function(){
  list(
    geom_line(),
    scale_color_identity(),
    scale_linewidth_identity(),
    scale_linetype_identity()
  )
}

element_time_breaks <- function(x_max = 48, x_breaks = 12, y_seq = seq.int(-1,1, by = 1), set_limits = c(min(y_seq),max(y_seq))){
  list(
    scale_x_continuous(breaks = seq.int(0, x_max, by = x_breaks), limits = c(0, x_max)),
    scale_y_continuous(breaks = y_seq),
    coord_cartesian(ylim = set_limits)
  )
}
element_time_theme <- function(x_lab = "Time (h)", y_lab = "Relative Expression", scale_text = 1.6, scale_title = 1.7){
  list(
    theme_adobe(),
    theme(legend.position = "none",
          axis.text = element_text(size = rel(scale_text), color = "black"),
          axis.title = element_text(size = rel(scale_title), color = "black"),
          axis.ticks = element_line(color = "black")
          ),
    labs(x = x_lab,
         y = y_lab),
    guides(color = "none")
  )
}

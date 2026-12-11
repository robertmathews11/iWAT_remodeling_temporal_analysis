# Time plot element wrapper
plot_time <- function(input_data, set_filepath,
                      line = element_time_line(),
                      ribbon = element_time_spread(),
                      background = element_time_background(),
                      breaks = element_time_breaks(),
                      theme = element_time_theme()
                      ){
  
  p1 <- input_data %>%
    ggplot(aes(x = time, y = expression, group = group,
               color = color, fill = fill,
               linewidth = linewidth, linetype = linetype)) +
    background +
    ribbon +
    line +
    breaks +
    theme
    
    adjust_filepath <- str_c(set_filepath,".pdf")
    
    pdf(file = adjust_filepath, width = 5.5, height = 3, bg = "transparent")
    invisible(print(p1))
    dev.off()
    
    return(adjust_filepath)
}

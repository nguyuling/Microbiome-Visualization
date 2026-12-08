set.seed(2)
x <- runif(500)
y <- 4 * x ^2 + rnorm(length(x), sd = 4)
group <- ifelse(x < 0.4, "A", ifelse(x > 0.8, "C", "B"))
x <- x + runif(length(x), -0.15, 0.15)
df <- data.frame(x = x, y = y, group = group)

# plot with by confidence level using color
ggplot(df, aes(x = x, y = y)) +
    geom_point() +
    stat_ellipse(level = 0.9) + # default color = 1 (black)
    stat_ellipse(color = 2) + # default level = 0.95 (confidence level 95%)
    stat_ellipse(level = 0.99, color = 3)

# plot with segmented ellipse
ggplot(df, aes(x = x, y = y)) +
    geom_point() +
    stat_ellipse(segments = 10)

# plot by group using color and linetype
ggplot(df, aes(x = x, y = y, color = group, linetype = group)) +
    geom_point() +
    stat_ellipse()

# filled polygon shape with 0.25 opacity
ggplot(df, aes(x = x, y = y)) +
    geom_point() +
    stat_ellipse(geom = "polygon", fill = 4, alpha = 0.25)

# filled based on groups with 0.25 opacity
ggplot(df, aes(x = x, y = y, colour = group)) +
    geom_point() +
    stat_ellipse(geom = "polygon", aes(fill = group, alpha = 0.25))

# comparison between t- and norm- distribution ellipse
ggplot(df, aes(x = x, y = y, color = group)) +
    geom_point() +
    stat_ellipse(type = "t") +
    stat_ellipse(type = "norm", linetype = 2)

# t-distribution (lower peak)
ggplot(df, aes(x = x, y = y)) +
    geom_point() +
    stat_ellipse(type = "t")

# normal-distribution (taller peak)
ggplot(df, aes(x = x, y = y)) +
    geom_point() +
    stat_ellipse(type = "norm")

# fixed-radius boundaries around group centroids
ggplot(df, aes(x = x, y = y)) +
    geom_point() +
    stat_ellipse(type = "euclid")


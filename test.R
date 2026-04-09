# Docs: https://www.rdocumentation.org/packages/gtrendsR/versions/1.5.1/topics/gtrends

library(gtrendsR)
library(dplyr)

from_web_mecfs_22_yr <- read_csv("data/from_web_mecfs_22_yr.csv", 
                                 skip = 1)
mecfs_topic <- "/m/0dctd"
other_search_term = "ME/CFS"

# res1 <- gtrends(mecfs_topic, geo="US", time = "2004-01-01 2026-03-24")
res2 <- gtrends(other_search_term, geo="US", time = "2004-01-01 2026-03-24")

merged <- merge(res1$interest_by_region, res2$interest_by_region, by="location")

# Fit the regression
fit <- lm(hits.y ~ hits.x, 
          data = merged)

# Plot
plot(merged$hits.x, 
     merged$hits.y,
     xlab = "ME/CFS Topic",
     ylab = other_search_term,
     xlim=c(60, 105))

# Add regression line
abline(fit, col = "blue")

# Label only the top 10 points from each term
top_idx <- union(
  order(merged$hits.x, decreasing = TRUE)[1:10],
  order(merged$hits.y, decreasing = TRUE)[1:10]
)
top <- merged[top_idx, ]

text(top$hits.x,
     top$hits.y,
     labels = top$location,
     pos = 4)

summary(fit)

# Spearman
spearman <- cor.test(merged$hits.x, merged$hits.y, method = "spearman")
spearman

# Kendall tau
kendall <- cor.test(merged$hits.x, merged$hits.y, method = "kendall")
kendall

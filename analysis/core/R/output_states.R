# Numbat 1.5.2 reports the first maximum over five of the six probabilities.
# This readout is added only at the output boundary.
numbat_map5 <- function(post) {
    states <- c("neu", "loh", "del", "amp", "bamp")
    score <- post$p_neu
    label <- rep.int("neu", length(score))
    for (state in states[-1L]) {
        value <- post[[paste0("p_", state)]]
        take <- !is.na(value) & (is.na(score) | value > score)
        label[take] <- state
        score[take] <- value[take]
    }
    label[is.na(score)] <- NA_character_
    label
}

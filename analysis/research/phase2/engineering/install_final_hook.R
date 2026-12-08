core <- haploswiftCore::run_haploswift
steps <- as.list(body(core))
target <- which(vapply(steps,function(x) is.call(x) && length(x)==3L &&
    identical(x[[2]],quote(bulk_clones)) && is.call(x[[3]]) &&
    identical(x[[3]][[1]],quote(make_group_bulks)),logical(1)))
stopifnot(length(target)==1L)
steps[[target]][[3]][[1]] <- quote(indexed_final)
scope <- new.env(parent=environment(core))
scope$indexed_final <- indexed_final
body(core) <- as.call(steps)
environment(core) <- scope
utils::assignInNamespace("run_haploswift",core,"haploswiftCore")

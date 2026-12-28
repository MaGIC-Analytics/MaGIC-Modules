# For the test of a classifier that scDblFinder does not train and says nothing about: read by R at
# its start (R_PROFILE_USER). Once scDblFinder is attached, its scoring step is told to use a score
# that needs no classifier.
setHook(packageEvent("scDblFinder", "attach"), function(...) {
    scoring <- utils::getFromNamespace(".scDblscore", "scDblFinder")
    utils::assignInNamespace(".scDblscore", function(d, scoreType, ...) scoring(d, scoreType = "weighted", ...), "scDblFinder")
})

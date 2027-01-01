#' @importFrom nat.utils id2char
#' @export
nat.utils::id2char

# a private function to turn a query
default_id_fun <- function(ids, metafun, integer64=FALSE) {
  metafun=match.fun(metafun)
  ids=metafun(ids)[["id"]]
  ids=id2char(ids)
  ids
}

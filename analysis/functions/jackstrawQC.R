jackstraw_qc = function(obj) {
  obj$obs.stat[obj$obs.stat < 0] <- NA
  obj$p.value[is.na(obj$obs.stat)] <- NA
  obj$null.stat[obj$null.stat < 0] <- NA
  return(obj)
}
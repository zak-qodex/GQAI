# one pass: op counts, conditional Toffolis, PUSH blocks with their Toffoli counts
{
  op=$1; cnt[op]++
  if (op=="PUSH_CONDITION") { depth++; if (depth==1) { bs=NR; bt=0; bc=$3 } ; next }
  if (op=="POP_CONDITION") { if (depth==1) { nb++; if (bt>0) { tb++; ttb+=bt; print "BLOCK " bs " " NR " " bc " tof " bt > "/dev/stderr" } } depth--; next }
  if (op=="CCX"||op=="CCZ"||op=="CSWAP") {
    tof++
    if (depth>0) { bt++ } else if ($0 ~ / if /) { inl++; print "INLINE " NR " " $0 > "/dev/stderr" }
  }
}
END {
  for (o in cnt) print o, cnt[o]
  print "toffoli", tof, "in_blocks", ttb, "inline_cond", inl, "blocks", nb, "blocks_with_tof", tb
}

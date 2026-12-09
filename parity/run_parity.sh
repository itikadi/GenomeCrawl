#!/usr/bin/env bash
# Runs Tobias K. Karakach's scripts (environment set-up removed, see strip_env.R)
# and the packages on the same inputs, and compares everything they produce.
# Run inside the image built from docker/Dockerfile (genomecrawl-dev:local),
# from the genomecrawl folder, with the
# WilmTumorBenchmark clone mounted at /src:
#   docker run --rm -v <genomecrawl>:/work -v <WilmTumorBenchmark>:/src:ro \
#     -w /work genomecrawl-dev:local bash parity/run_parity.sh
set -u
export R_LIBS_USER=/tmp/lib; mkdir -p $R_LIBS_USER
R CMD INSTALL --no-test-load genomecrawlBasic >/dev/null 2>&1 && R CMD INSTALL --no-test-load genomecrawlPlus >/dev/null 2>&1 || { echo "install failed"; exit 1; }
W=/tmp/parity; rm -rf $W; mkdir -p $W/in; P=$(pwd)/parity
Rscript $P/strip_env.R /src $W/orig_scripts
cp $W/orig_scripts/*_removed_lines.txt $P/
Rscript $P/make_inputs.R $W/in $(pwd) 2>/dev/null
fails=0

basic_case () {  # name, package, then key=value args
  local name=$1 pkg=$2; shift 2; local d=$W/$name; mkdir -p $d
  (cd $d && Rscript -e "source('$W/orig_scripts/genome_crawl_edgeR.R'); source('$P/collect.R'); collect('basic_orig', 'orig.rds')" "$@" outdir=$d/orig_out > orig.log 2>&1); echo "orig exit $?" >> $d/orig.log
  local cli=$(Rscript -e "cat(system.file('scripts','genome_crawl.R',package='$pkg'))")
  (cd $d && Rscript -e "source('$cli'); source('$P/collect.R'); collect('basic_pkg', 'pkg.rds')" "$@" outdir=$d/pkg_out > pkg.log 2>&1); echo "pkg exit $?" >> $d/pkg.log
  if [ -f $d/orig.rds ]; then Rscript $P/compare.R $d/orig.rds $d/pkg.rds $d/orig_out $d/pkg_out "$name ($pkg)" || fails=$((fails+1))
  else echo; echo "== $name ($pkg) =="; tail -n 3 $d/orig.log | sed 's/^/  orig: /'; tail -n 3 $d/pkg.log | sed 's/^/  pkg:  /'; fi
}
for pkg in genomecrawlBasic genomecrawlPlus; do
  basic_case demo_$pkg $pkg counts_file= "design_formula=~ 0 + group"
  basic_case csv_$pkg $pkg counts_file=$W/in/counts.csv sample_sheet=$W/in/meta.csv annotation_file=$W/in/annot.csv
  basic_case fc_$pkg $pkg counts_file=$W/in/fc.tsv sample_sheet=$W/in/meta_fc.tsv annotation_file= "design_formula=~ 0 + group" \
    center_mode=gene kernel=tricube sg_degree=3 min_genes=8 run_fry=FALSE run_aggregate=FALSE chrom_sizes_file=$W/in/chrom.sizes
  basic_case grid0_$pkg $pkg counts_file= "design_formula=~ 0 + group" sg_degree=0 window_size=5e6 step_size=5e5 precision_weights=FALSE strip_gene_version=FALSE fdr_cutoff=0.1
done
# three groups: both stop while writing run_info.txt; the tables must match
d=$W/three; mkdir -p $d
(cd $d && Rscript $W/orig_scripts/genome_crawl_edgeR.R counts_file=$W/in/counts.csv sample_sheet=$W/in/meta3.csv annotation_file=$W/in/annot.csv outdir=$d/orig_out > orig.log 2>&1); oe=$?
(cd $d && Rscript $(Rscript -e "cat(system.file('scripts','genome_crawl.R',package='genomecrawlBasic'))") counts_file=$W/in/counts.csv sample_sheet=$W/in/meta3.csv annotation_file=$W/in/annot.csv outdir=$d/pkg_out > pkg.log 2>&1); pe=$?
echo; echo "== three groups (genomecrawlBasic) =="
echo "  orig exit $oe: $(grep -m1 -i error $d/orig.log)"; echo "  pkg  exit $pe: $(grep -m1 -i error $d/pkg.log)"
for f in gene_level_results.tsv window_results.tsv significant_regions.tsv; do
  cmp -s $d/orig_out/$f $d/pkg_out/$f && echo "  OK   file $f" || { echo "  FAIL file $f"; fails=$((fails+1)); }
done
grep -h "Tested contrasts" $d/orig.log $d/pkg.log | sed 's/^/  /'

ref_case () {  # name, then key=value args
  local name=$1; shift; local d=$W/$name; mkdir -p $d
  (cd $d && Rscript -e "source('$W/orig_scripts/06_genome_crawl_Reference.R'); source('$P/collect.R'); collect('ref_orig', 'orig.rds')" \
     expression_file=$W/in/expression.rds annotation_file=$W/in/annotation.rds artefact_file=$W/in/artefacts.csv \
     deconvolution_file=/nonexistent outdir=$d/orig_out report_dir=$d/orig_out/report "$@" > orig.log 2>&1); echo "orig exit $?" >> $d/orig.log
  local cli=$(Rscript -e "cat(system.file('scripts','genome_crawl_reference.R',package='genomecrawlPlus'))")
  (cd $d && Rscript -e "source('$cli'); source('$P/collect.R'); collect('ref_pkg', 'pkg.rds')" \
     expression_file=$W/in/expression.rds annotation_file=$W/in/annotation.rds artefact_file=$W/in/artefacts.csv \
     outdir=$d/pkg_out report_dir=$d/pkg_out/report "$@" > pkg.log 2>&1); echo "pkg exit $?" >> $d/pkg.log
  if [ -f $d/orig.rds ] && [ -f $d/pkg.rds ]; then Rscript $P/compare.R $d/orig.rds $d/pkg.rds $d/orig_out $d/pkg_out "$name (genomecrawlPlus)" || fails=$((fails+1))
  else echo; echo "== $name =="; tail -n 5 $d/orig.log | sed 's/^/  orig: /'; tail -n 5 $d/pkg.log | sed 's/^/  pkg:  /'; fails=$((fails+1)); fi
}
ref_case ref_main groups=Primary,Normal
ref_case ref_variant groups=Primary center_mode=gene sg_degree=3 kernel=tricube min_genes=12 min_abs_sg_lfc=0.1 run_sensitivity=FALSE score_sd=2

mkdir -p $P/last_run && cp $W/*/*.log $P/last_run/ 2>/dev/null; for x in $W/*/; do n=$(basename $x); [ -f $x/orig.log ] && cp $x/orig.log $P/last_run/$n.orig.log; [ -f $x/pkg.log ] && cp $x/pkg.log $P/last_run/$n.pkg.log; done; rm -f $P/last_run/orig.log $P/last_run/pkg.log
# expected values for the packages' tests, taken from the original scripts' runs
for pkg in genomecrawlBasic genomecrawlPlus; do
  fx=$(pwd)/$pkg/tests/testthat/fixtures; mkdir -p $fx
  cp $W/demo_genomecrawlBasic/orig_out/significant_regions.tsv $fx/demo_significant_regions.tsv
  gzip -c $W/demo_genomecrawlBasic/orig_out/window_results.tsv > $fx/demo_window_results.tsv.gz
done
fx=$(pwd)/genomecrawlPlus/tests/testthat/fixtures
for f in regions_Reference.csv arms_Reference.csv sensitivity.csv arm_score_calls_summary.csv; do cp $W/ref_main/orig_out/$f $fx/ref_$f; done
echo; echo "Failures: $fails"
exit $fails

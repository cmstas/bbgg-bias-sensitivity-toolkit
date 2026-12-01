#!/bin/bash
# Stage "envelopes": build fTest with the fixed goodness of fit, rerun it for every card tag of config.sh with the
# options of the original production (read from the original job scripts), and assemble a card area whose
# Models_<tag>/background holds the new envelopes. Later stages use it automatically (VK_FF switches to it).
set -e
W=$VK_WORK/fixed_envelopes; B=$W/build/Background; A=$W/Combine; mkdir -p $W $A
python3 $VK_KIT/envelopes/patch_ftest.py
[ -d $W/build/tdrStyle ] || cp -r $VK_FF_ORIG/tdrStyle $W/build/
BP=$(cd $CMSSW_BASE/src && scram tool info boost | awk -F= '/BOOST_BASE/ {print $2}')
(cd $B && make -j4 all BOOST_PATH=$BP > $W/build.log 2>&1) || { echo "fTest build failed, see $W/build.log"; exit 1; }
JB=$VK_FF_ORIG/Background
for TAG in $(for e in "${MASSES[@]}"; do IFS='|' read -r N FT TT <<< "$e"; echo ${FT//,/ }; done | tr ' ' '\n' | sort -u); do
  O=$W/fTest/$TAG; mkdir -p $O/bkgfTest-Data
  for J in $JB/outdir_bbggres_$TAG/fTestParallel/jobs/sub_Mgg_fTestParallel_bbggres_cat*.sh; do
    C=$(basename $J .sh); C=${C#sub_Mgg_fTestParallel_bbggres_}
    L=$(grep -h "runBackgroundScripts.sh" $J | head -1)
    FILE=$(echo $L | sed 's/.* -i \([^ ]*\) .*/\1/'); OFF=$(echo $L | sed 's/.*--catOffset \([0-9]*\).*/\1/')
    (cd $B && nice -n 19 ./bin/fTest -i $FILE --saveMultiPdf $O/CMS-HGG_multipdf_$C.root -D $O/bkgfTest-Data -f $C --isData 1 --year 2016-2025 \
       --catOffset $OFF --massLow 100 --massHigh 180 --fitType mgg --binWidth 2 --mggName mass --mjjName dijet_mass > $O/fTest_$C.log 2>&1) &
  done
  wait
  mkdir -p $A/Models_$TAG/background; [ -e $A/Models_$TAG/signal ] || ln -s $VK_FF_ORIG/Combine/Models_$TAG/signal $A/Models_$TAG/signal
  rm -rf $A/Datacard_2016-2025_cats_$TAG; cp -r $VK_FF_ORIG/Combine/Datacard_2016-2025_cats_$TAG $A/
  cp $O/CMS-HGG_multipdf_*.root $A/Models_$TAG/background/
  echo "$TAG: $(ls $O/CMS-HGG_multipdf_*.root | wc -l) categories refitted"
done
python3 $VK_KIT/envelopes/compare_envelopes.py $VK_FF_ORIG/Combine $A | tee $VK_WORK/results/envelope_changes.txt

#!/bin/csh -f
set noclobber
set nonomatch=1
set echo

foreach type (Beta Delta Alpha Duct Acinar Blood-T)
    foreach bed (genes.$type.bed)
	foreach bw ($type.{5hmC,modC,5mC}.clean.bigwig)
	    set matrix = $bed:r:r.$bw:r:r.tab.gz
	    if ! -e $matrix then
		computeMatrix scale-regions -R $bed -S $bw \
		    --binSize 1000 \
		    -b 25000 -a 25000 \
		    --regionBodyLength 40000 \
		    --scale 100 \
		    -out $matrix -p 10 >& /dev/null
	    endif

	    if ! -e $matrix:r:r.png then
		plotProfile -m $matrix \
		    -o $matrix:r:r.png \
		    --outFileNameData $matrix:r:r.xls
	    endif
	end
    end
end

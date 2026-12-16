#!/bin/bash

# ==============================================================================
# Lep-MAP3 - Linkage Mapping
# ==============================================================================

mkdir -p 2_filtered 3_Map 4_Order 4_Order/logs

# 1. ParentCall2: Call parental genotypes and remove non-informative markers
java -cp /gpfs01/v2/Q8229/bsf/Kishor/Linkage_mapping/lepmap/bin ParentCall2 \
    data=LepMap_WholeDataset_N_1075_SNPs_4582_UNFILTERED.txt \
    removeNonInformative=1 \
    > 2_filtered/2_1_filtered_4276

# 2. Filtering2: Filter markers by segregation distortion (dataTolerance = 0.001)
java -cp /gpfs01/v2/Q8229/bsf/Kishor/Linkage_mapping/lepmap/bin Filtering2 \
    data=2_filtered/2_1_filtered_4276 \
    dataTolerance=0.001 \
    > 2_filtered/2_2_filtered_default_4276

# 3. SeparateChromosomes2: Assign core markers to linkage groups (LOD = 30, sizeLimit = 50)
java -cp /gpfs01/v2/Q8229/bsf/Kishor/Linkage_mapping/lepmap/bin SeparateChromosomes2 \
    data=2_filtered/2_2_filtered_default_4276 \
    lodLimit=30 \
    sizeLimit=50 \
    > 3_Map/map_LOD30.txt

# Check marker counts per LG after SeparateChromosomes2
echo "=== Marker counts after SeparateChromosomes2 (LOD 30) ==="
grep -v '^#' 3_Map/map_LOD30.txt | cut -f1 | sort -n | uniq -c

# 4. JoinSingles2All: Assign remaining unmapped markers to existing LGs (LOD = 5, diff = 2)
java -cp /gpfs01/v2/Q8229/bsf/Kishor/Linkage_mapping/lepmap/bin JoinSingles2All \
    map=3_Map/map_LOD30.txt \
    data=2_filtered/2_2_filtered_default_4276 \
    lodLimit=5 \
    lodDifference=2 \
    iterate=1 \
    numThreads=8 \
    > 3_Map/map_LOD30_LOD5.txt

# Check marker counts per LG after JoinSingles2All
echo "=== Marker counts after JoinSingles2All (LOD 5) ==="
grep -v '^#' 3_Map/map_LOD30_LOD5.txt | cut -f1 | sort -n | uniq -c

# 5. OrderMarkers2 (Female map, informativeMask=23): Order LGs 1 to 7 (50 replicates each)
for LG in 1 2 3 4 5 6 7; do
    for REP in {1..50}; do
        java -cp /gpfs01/v2/Q8229/bsf/Kishor/Linkage_mapping/lepmap/bin OrderMarkers2 \
            data=2_filtered/2_2_filtered_default_4276 \
            map=3_Map/map_LOD30_LOD5.txt \
            numThreads=2 \
            numMergeIterations=20 \
            numPolishIterations=5 \
            hyperPhaser=1 \
            phasingIterations=1 \
            chromosome=$LG \
            informativeMask=23 \
            useHaldane=1 \
            randSeed=$REP \
            > 4_Order/BSF_Female_LG${LG}_REP${REP}.txt \
            2> 4_Order/logs/BSF_Female_LG${LG}_REP${REP}.err
    done
done

# 6. OrderMarkers2 (Male map, informativeMask=13): Order LGs 1 to 7 (50 replicates each)
for LG in 1 2 3 4 5 6 7; do
    for REP in {1..50}; do
        java -cp /gpfs01/v2/Q8229/bsf/Kishor/Linkage_mapping/lepmap/bin OrderMarkers2 \
            data=2_filtered/2_2_filtered_default_4276 \
            map=3_Map/map_LOD30_LOD5.txt \
            numThreads=2 \
            numMergeIterations=20 \
            numPolishIterations=5 \
            hyperPhaser=1 \
            phasingIterations=1 \
            chromosome=$LG \
            informativeMask=13 \
            useHaldane=1 \
            randSeed=$REP \
            > 4_Order/BSF_Male_LG${LG}_REP${REP}.txt \
            2> 4_Order/logs/BSF_Male_LG${LG}_REP${REP}.err
    done
done

# 7. OrderMarkers2 (Evaluate Male map using the single best Female order per LG, improveOrder=0)
for LG in 1 2 3 4 5 6 7; do
    BEST_FEMALE=$(awk '/likelihood =/ {print $NF, FILENAME}' 4_Order/BSF_Female_LG${LG}_REP*.txt \
        | sort -gr \
        | awk 'NR==1 {print $2}')

    echo "=== LG ${LG}: Best female order is ${BEST_FEMALE} ==="

    java -cp /gpfs01/v2/Q8229/bsf/Kishor/Linkage_mapping/lepmap/bin OrderMarkers2 \
        data=2_filtered/2_2_filtered_default_4276 \
        evaluateOrder=${BEST_FEMALE} \
        improveOrder=0 \
        numThreads=2 \
        phasingIterations=3 \
        chromosome=$LG \
        informativeMask=13 \
        useHaldane=1 \
        randSeed=1 \
        > 4_Order/BSF_Male_on_BestFemale_LG${LG}.txt \
        2> 4_Order/logs/BSF_Male_on_BestFemale_LG${LG}.err
done

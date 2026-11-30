
#!/bin/bash

# ============================================================
# DKRZ VERSITY (ATLAS) ARCHIVE RETRIEVAL SCRIPT
#
# Experiments:
#   Veg_CNTRL, Veg_HE, Veg_LE, Veg_max, Veg_REF
#
# Workflow:
#   1. Check archive contents
#   2. Stage archived tar files from tape
#   3. Wait for staging completion
#   4. Copy tar files to local storage
#   5. Wait for copy completion
#   6. Check and extract tar files
#
# ============================================================

# ------------------------------------------------------------
# 1. CONFIGURATION
# ------------------------------------------------------------

# DKRZ archive location
TAPE_BASE="/hsm/arch/gg0028/28/Jacob2023/Runs"

# Local restoration directory
# ATLAS retrieval supports writing directly to /scratch.
RESTORE_BASE="/scratch/g/g260114/wwm_veg_restored"

# Experiment folders
VEG_FOLDERS=(
    Veg_CNTRL
    Veg_HE
    Veg_LE
    Veg_max
    Veg_REF
)

# Expected archive files
ARCHIVE_FILES=(
    inputs.tar
    outputs1.tar
    outputs2.tar
)

# Check interval and maximum wait for manual confirmation
# No automatic assumptions about job completion are made.

# ------------------------------------------------------------
# 2. INITIAL SETUP
# ------------------------------------------------------------

echo "============================================================"
echo " DKRZ VERSITY RETRIEVAL"
echo "============================================================"

# Load ATLAS software
module load tape || {
    echo "ERROR: Could not load tape module."
    exit 1
}

# Check that ATLAS is available
command -v atlas >/dev/null 2>&1 || {
    echo "ERROR: atlas command not found."
    exit 1
}

# Check login
echo ""
echo "Checking ATLAS session..."
atlas status || {
    echo "Please authenticate using: atlas login"
    exit 1
}

# Create local restoration directory
mkdir -p "$RESTORE_BASE"

echo ""
echo "Archive:      $TAPE_BASE"
echo "Destination:  $RESTORE_BASE"

# ------------------------------------------------------------
# 3. CHECK ARCHIVE CONTENTS
# ------------------------------------------------------------

echo ""
echo "============================================================"
echo " STEP 1: CHECKING ARCHIVE CONTENTS"
echo "============================================================"

AVAILABLE_FOLDERS=()
declare -A AVAILABLE_FILES

for veg in "${VEG_FOLDERS[@]}"; do

    echo ""
    echo "Checking $veg ..."

    veg_path="$TAPE_BASE/$veg"

    if ! atlas ls "$veg_path" >/dev/null 2>&1; then
        echo "  Folder not found in archive."
        continue
    fi

    AVAILABLE_FOLDERS+=("$veg")

    for file in "${ARCHIVE_FILES[@]}"; do

        if atlas ls "$veg_path/$file" >/dev/null 2>&1; then
            echo "  FOUND: $file"
            AVAILABLE_FILES["$veg/$file"]=1
        else
            echo "  MISSING: $file"
        fi

    done

done

if [ ${#AVAILABLE_FOLDERS[@]} -eq 0 ]; then
    echo "ERROR: No experiment folders found."
    exit 1
fi

echo ""
echo "Available experiment folders:"
printf '  %s\n' "${AVAILABLE_FOLDERS[@]}"

# ------------------------------------------------------------
# 4. STAGE ARCHIVED FILES FROM TAPE
# ------------------------------------------------------------

echo ""
echo "============================================================"
echo " STEP 2: STAGING ARCHIVED FILES"
echo "============================================================"

echo ""
echo "IMPORTANT:"
echo "Staging transfers archived data from tape into online cache."
echo "This operation is asynchronous."

# Submit one staging request per available experiment.
# Previously submitted jobs can be checked separately to avoid
# submitting duplicate requests.

STAGE_JOBS=()

for veg in "${AVAILABLE_FOLDERS[@]}"; do

    echo ""
    echo "Staging $veg ..."

    output=$(atlas stage -r "$TAPE_BASE/$veg" 2>&1)
    echo "$output"

    job_id=$(echo "$output" | sed -n \
        's/.*stage job submitted: *\([0-9][0-9]*\).*/\1/p')

    if [ -n "$job_id" ]; then
        STAGE_JOBS+=("$job_id")
    else
        echo "WARNING: Could not identify staging job ID for $veg."
    fi

done

echo ""
echo "Submitted staging jobs:"
printf '  %s\n' "${STAGE_JOBS[@]}"

# ------------------------------------------------------------
# 5. WAIT FOR STAGING COMPLETION
# ------------------------------------------------------------

echo ""
echo "============================================================"
echo " STEP 3: CHECK STAGING COMPLETION"
echo "============================================================"

echo ""
echo "Check every staging job using:"

for job in "${STAGE_JOBS[@]}"; do
    echo "atlas jobs get $job"
done

echo ""
echo "You can also list all jobs using:"
echo "atlas jobs list"

echo ""
read -r -p "Have ALL staging jobs completed successfully? (yes/no): " answer

if [[ "$answer" != "yes" ]]; then
    echo "Stopping here. Check the staging jobs and rerun the retrieval"
    echo "section after they have completed."
    exit 0
fi




# ------------------------------------------------------------
# 6. RETRIEVE FILES FROM ARCHIVE
# ------------------------------------------------------------

echo ""
echo "============================================================"
echo " STEP 4: COPYING FILES TO LOCAL STORAGE"
echo "============================================================"

COPY_JOBS=()

for veg in "${AVAILABLE_FOLDERS[@]}"; do

    echo ""
    echo "Retrieving $veg ..."

    restore_dir="$RESTORE_BASE/$veg"
    mkdir -p "$restore_dir"

    for file in "${ARCHIVE_FILES[@]}"; do

        # Skip files that were not found in the archive
        if [[ -z "${AVAILABLE_FILES[$veg/$file]+x}" ]]; then
            continue
        fi

        src="$TAPE_BASE/$veg/$file"

        echo "Copying $file ..."

        output=$(atlas cp "$src" "$restore_dir/" 2>&1)
        echo "$output"

        job_id=$(echo "$output" | sed -n \
            's/.*copy job submitted: *\([0-9][0-9]*\).*/\1/p')

        if [ -n "$job_id" ]; then
            COPY_JOBS+=("$job_id")
        else
            echo "WARNING: Could not identify copy job for $file"
        fi

    done

done

# ------------------------------------------------------------
# 7. WAIT FOR RETRIEVAL COMPLETION
# ------------------------------------------------------------

echo ""
echo "============================================================"
echo " STEP 5: CHECKING RETRIEVAL JOBS"
echo "============================================================"

echo ""
echo "Check all copy jobs using:"

for job in "${COPY_JOBS[@]}"; do
    echo "atlas jobs get $job"
done

echo ""
echo "Or list all jobs using:"
echo "atlas jobs list"

echo ""
read -r -p "Have ALL copy jobs completed successfully? (yes/no): " answer

if [[ "$answer" != "yes" ]]; then
    echo "Stopping. Check the copy jobs before proceeding."
    exit 0
fi

# ------------------------------------------------------------
# 8. VERIFY LOCAL TARBALLS
# ------------------------------------------------------------

echo ""
echo "============================================================"
echo " STEP 6: VERIFYING DOWNLOADED TARBALLS"
echo "============================================================"

for veg in "${AVAILABLE_FOLDERS[@]}"; do

    echo ""
    echo "Checking $veg ..."

    restore_dir="$RESTORE_BASE/$veg"

    for file in "${ARCHIVE_FILES[@]}"; do

        if [ -f "$restore_dir/$file" ]; then
            echo "  FOUND locally: $file"

            # Test tar archive integrity without extracting
            if tar -tf "$restore_dir/$file" >/dev/null 2>&1; then
                echo "  VALID tar archive: $file"
            else
                echo "  ERROR: Tar archive may be corrupted: $file"
            fi
        else
            echo "  MISSING locally: $file"
        fi

    done

done

# ------------------------------------------------------------
# 9. EXTRACT TARBALLS
# ------------------------------------------------------------

echo ""
echo "============================================================"
echo " STEP 7: EXTRACTING EXPERIMENT DATA"
echo "============================================================"

for veg in "${AVAILABLE_FOLDERS[@]}"; do

    echo ""
    echo "Extracting $veg ..."

    restore_dir="$RESTORE_BASE/$veg"

    cd "$restore_dir" || continue

    for file in "${ARCHIVE_FILES[@]}"; do

        # Extract only existing and valid tarballs
        if [ -f "$file" ] && tar -tf "$file" >/dev/null 2>&1; then

            echo "Extracting $file ..."
            tar -xf "$file" || {
                echo "ERROR extracting $file"
                continue
            }

            echo "Successfully extracted $file"

        fi

    done

done

# ------------------------------------------------------------
# 10. FINAL SUMMARY
# ------------------------------------------------------------

echo ""
echo "============================================================"
echo " FINAL RESTORATION SUMMARY"
echo "============================================================"

for veg in "${VEG_FOLDERS[@]}"; do

    echo ""
    echo "$veg:"

    if [ -d "$RESTORE_BASE/$veg" ]; then

        echo "  Restored directory exists."

        for dir in inputs outputs11 outputs12; do

            if [ -d "$RESTORE_BASE/$veg/$dir" ]; then
                echo "  FOUND: $dir/"
            else
                echo "  NOT FOUND: $dir/"
            fi

        done

    else
        echo "  NOT AVAILABLE / NOT RESTORED"
    fi

done

echo ""
echo "============================================================"
echo " RESTORATION PROCESS FINISHED"
echo "============================================================"

echo ""
echo "Restoration directory:"
echo "$RESTORE_BASE"

echo ""
echo "Please inspect the restored experiment folders."

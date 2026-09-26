
https://github.com/showteeth/GEfetch2R/tree/main
runs SRR9004325 and SRR9004326

nextflow run ~/scMitoCrypt-nextflow/pipeline/main.nf -stub -resume -work-dir "$EPHEMERAL/nf-work/$(basename $PWD)"

cd exampleDataset
nextflow run ~/scMitoCrypt-nextflow/pipeline/main.nf -profile pbs -resume -work-dir "$EPHEMERAL/nf-work/$(basename $PWD)"

chmod +x ~/scMitoCrypt-nextflow/pipeline/bin/rename_10x.py (need to make any new python scripts executabl)

---

Anything downstream of a changed step has to rerun, because its inputs changed. Upstream steps aren't affected, so no re-download and no realignment.

The usual conditions still apply: same launch folder, same -work-dir, the right session (-resume picks the latest; use -resume <session_id> if a broken run came in between), and the work folders not yet purged.
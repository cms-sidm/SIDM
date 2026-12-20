"""Write the condor job list and the per-chunk file lists of one table run from its committed jobs table.

    python write_jobs.py JOBS_TXT_GZ RUN_DIR

JOBS_TXT_GZ is jobs_2018.txt.gz or jobs_2024_genfilt.txt.gz: one line per input file (sample, chunk, file),
the chunks and files that produced the tables in ../inputs. Writes RUN_DIR/filelists/<sample>_<chunk>.txt and
RUN_DIR/job_args.txt (sample, chunk, absolute path of its file list), the job list that submit.sub queues and
merge_local.py checks the outputs against.
"""
import collections
import gzip
import os
import sys


def main():
    """Group the files by (sample, chunk) in the order of the table and write the lists."""
    jobs, run_dir = sys.argv[1], os.path.abspath(sys.argv[2])
    os.makedirs(f"{run_dir}/filelists", exist_ok=True)
    chunks = collections.OrderedDict()
    with gzip.open(jobs, "rt", encoding="utf-8") as f:
        for line in f:
            sample, chunk, path = line.split()
            chunks.setdefault((sample, chunk), []).append(path)
    with open(f"{run_dir}/job_args.txt", "w", encoding="utf-8") as out:
        for (sample, chunk), files in chunks.items():
            filelist = f"{run_dir}/filelists/{sample}_{chunk}.txt"
            with open(filelist, "w", encoding="utf-8") as g:
                g.write("\n".join(files) + "\n")
            out.write(f"{sample} {chunk} {filelist}\n")
    print(f"{len(chunks)} jobs, {sum(len(v) for v in chunks.values())} files")


if __name__ == "__main__":
    main()

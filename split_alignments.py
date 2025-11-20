import argparse
import os
import sys
import re
import uuid
import subprocess
from collections import defaultdict

from concurrent.futures import ProcessPoolExecutor, as_completed

from loguru import logger
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def parse_args():
    parser = argparse.ArgumentParser(description="Split chimeric reads from BAM alignment", usage='%(prog)s [options]')
    parser.add_argument('-in', '--input',
                        type=str, required=True,
                        help="Input alignment in BAM format")
    parser.add_argument('-out', '--output',
                        type=str, required=True,
                        help="Output directory")
    parser.add_argument('-prefix', '--prefix',
                        type=str, default="sample",
                        help="Prefix for output files (barcode or other identification string")
    parser.add_argument('-chunk', '--chunk_size',
                        type=int, default=5000,
                        help="Size of chunk for chimeric reads consensus")
    parser.add_argument('-an', '--ambiguous_nucleotides',
                        type=int, default=20,
                        help="Number of ambiguous nucleotides to split the read")
    parser.add_argument('-ml', '--min_length',
                        type=int, default=100,
                        help="Minimal length of fixed read to be processed")
    parser.add_argument('-p', '--split_processes',
                        type=int, default=20,
                        help="Number of processes for chimera fixing")
    parser.add_argument('-@', '--sam_processes',
                        type=int, default=4,
                        help="Number of processes for SAMtools")
    return parser.parse_args()


def process_sequence(read_id, chunk_id, directory):
    file_tmp_read_id = f"{directory}/tmp/{read_id}.sub"

    with open(file_tmp_read_id, "w") as wr:
        subprocess.run(["echo", f"{read_id}"], stdout=wr)

    process_view = subprocess.run(
        ["samtools", "view", "-h", "-N", file_tmp_read_id, f"{directory}/to_fix.sorted.bam"],
        stdout=subprocess.PIPE)

    with open(f"{directory}/chunk_{chunk_id}/{read_id}.fastq", "w") as wr:
        subprocess.run(
            ["samtools", "consensus", "-f", "FASTQ", "--ff", "SECONDARY", "-d", "1", "--no-use-MQ", "-"],
            stdout=wr, input=process_view.stdout)
        subprocess.run(["rm", file_tmp_read_id])


def process_fastq(input_file, output_descriptor, min_gap_length=20):
    base_name = os.path.splitext(os.path.basename(input_file))[0]

    for record in SeqIO.parse(input_file, "fastq"):
        seq = str(record.seq).upper()
        qual = record.letter_annotations["phred_quality"]

        # Find all continuous non-N segments
        segments = []
        last_end = 0

        # Find all large N-gaps
        for match in re.finditer(rf"N{{{min_gap_length},}}", seq):
            gap_start, gap_end = match.span()

            # Add segment before this gap
            if gap_start > last_end:
                segments.append((last_end, gap_start))

            last_end = gap_end

        # Add final segment after last gap
        if last_end < len(seq):
            segments.append((last_end, len(seq)))

        for i, (start_idx, end_idx) in enumerate(segments):
            seg_seq = seq[start_idx:end_idx]

            seg_qual = qual[start_idx:end_idx]
            new_record = SeqRecord(
                Seq(seg_seq),
                id=f"{base_name}_seg{i+1}",
                description=f"from {start_idx}-{end_idx}",
                letter_annotations={"phred_quality": seg_qual}
            )
            SeqIO.write(new_record, output_descriptor, "fastq")


def main():
    args = parse_args()

    if args.output:
        logger.remove()
        logger.add(sys.stderr, level="INFO", enqueue=True)
        logger.add(os.path.join(args.output, f"{args.prefix}.log"), level="TRACE", enqueue=True)

    if not os.path.exists(args.input):
        logger.critical("Input file does not exist")
        sys.exit()
    elif os.path.splitext(args.input)[1] != ".bam":
        logger.critical("Input file is not in BAM format")
        sys.exit()

    if not os.path.exists(args.output):
        logger.info(f"Creating output directory at {args.output}")
        os.makedirs(args.output)

    file_tags_and_flags = os.path.join(args.output, f"{args.prefix}_tags_n_flags.txt")
    logger.info(f"Tags and flags at {file_tags_and_flags}")

    # extracting tags and flags file
    with open(file_tags_and_flags, "w") as wr:
        logger.debug("Extracting tags and flags")
        process_view = subprocess.run(["samtools", "view", "-@", f"{args.sam_processes}", args.input],
                                      stdout=subprocess.PIPE)
        subprocess.run(["awk", '{print $1, $2}'], stdout=wr, input=process_view.stdout)

    # read the file and parse the rows
    with open(file_tags_and_flags, "r") as fr:
        lines = fr.read().splitlines()

    # словарь для хранения
    read_groups = defaultdict(list)

    logger.debug("Iterating over BAM records")
    for line in lines:
        current_read, current_status = line.split()
        read_groups[current_read].append(current_status)

    # три словаря для хранения read_id
    passing_reads = list()
    failed_reads = list()
    need_fix_reads = list()

    for read_id in read_groups:
        if len(read_groups[read_id]) == 1:
            # ID однозначных картирований
            if read_groups[read_id][0] == '0' or read_groups[read_id][0] == '16':
                passing_reads.append(read_id)
            else:
                failed_reads.append(read_id)
        else:
            need_fix_reads.append(read_id)

    file_passing_reads = os.path.join(args.output, f"{args.prefix}_passing_reads.txt")
    file_failed_reads = os.path.join(args.output, f"{args.prefix}_failed_reads.txt")
    file_fixing_reads = os.path.join(args.output, f"{args.prefix}_need_fix_reads.txt")

    logger.info(f"Passing reads: {len(passing_reads)} at {file_passing_reads}")
    logger.info(f"Failed reads: {len(failed_reads)} at {file_failed_reads}")
    logger.info(f"Need fix reads: {len(need_fix_reads)} at {file_fixing_reads}")

    with open(file_passing_reads, "w") as wr:
        for elem in passing_reads:
            wr.write(elem + "\n")
    with open(file_failed_reads, "w") as wr:
        for elem in failed_reads:
            wr.write(elem + "\n")
    with open(file_fixing_reads, "w") as wr:
        for elem in need_fix_reads:
            wr.write(elem + "\n")

    pwd_unique_ram_dir = os.path.join("/dev/shm", str(uuid.uuid4()), args.prefix)
    logger.info(f"Creating a unique directory at {pwd_unique_ram_dir}")
    os.makedirs(pwd_unique_ram_dir)

    indexes = [(i // args.chunk_size) + 1 for i in range(len(need_fix_reads))]
    set_of_indexes = set(indexes)
    logger.info(f"Found {len(set_of_indexes)} chunks, creating chunks dirs and tmp dir")
    for index in set_of_indexes:
        os.makedirs(os.path.join(pwd_unique_ram_dir, f"chunk_{index}"))
    os.mkdir(os.path.join(pwd_unique_ram_dir, "tmp"))

    file_sorted_fix_bam = os.path.join(pwd_unique_ram_dir, "to_fix.sorted.bam")
    logger.debug(f"Creating sorted BAM with failed reads at {file_sorted_fix_bam}")

    process_sort = subprocess.run(
        ["samtools", "view", "-h", "-N", file_fixing_reads, "-@", f"{args.sam_processes}", args.input],
        stdout=subprocess.PIPE
    )
    subprocess.run(["samtools", "sort", "-@", f"{args.sam_processes}", "-o", file_sorted_fix_bam, "-"],
                   input=process_sort.stdout)

    logger.info(f"Starting chimera fixing with {args.split_processes} processes")
    with ProcessPoolExecutor(max_workers=args.split_processes) as executor:
        # Submit tasks and get Future objects
        futures = [
            executor.submit(process_sequence,
                            c_read, c_idx, pwd_unique_ram_dir) for c_read, c_idx in zip(need_fix_reads, indexes)
            ]

        # Iterate over completed futures and retrieve results
        for future in as_completed(futures):
            future.result()

    logger.success("Done with chimera fixing")

    logger.info("Extracting passing reads")
    file_passing_fastq = os.path.join(pwd_unique_ram_dir, "passing.fastq")
    process_passing_bam = subprocess.run(
        ["samtools", "view", "-h", "-N", file_passing_reads, "-@", f"{args.sam_processes}", args.input],
        stdout=subprocess.PIPE
        )
    with open(file_passing_fastq, "w") as wr:
        subprocess.run(
            ["samtools", "fastq", "-@", f"{args.sam_processes}", "-"],
            input=process_passing_bam.stdout, stdout=wr
            )
    logger.info("Extracted passing reads")

    logger.info("Joining reads")
    chunked_reads = list()
    for index in set_of_indexes:
        chunk_read = os.path.join(pwd_unique_ram_dir, f"chunk_{index}.fastq")
        logger.debug(f"Created chunk read at {chunk_read}")
        reads = os.listdir(os.path.join(pwd_unique_ram_dir, f"chunk_{index}"))
        with open(chunk_read, "w") as wr:
            for read in reads:
                if os.path.splitext(read)[1] == ".fastq":
                    process_fastq(os.path.join(pwd_unique_ram_dir, f"chunk_{index}", read), wr,
                                  min_gap_length=args.ambiguous_nucleotides)
        logger.debug(f"Finished chunk read at {chunk_read}")
        chunked_reads.append(chunk_read)

    file_out_fastq = os.path.join(args.output, f"{args.prefix}_passing.fastq.gz")
    logger.debug("Joining chunks into ")
    subprocess.run(
        ["seqkit", "seq", "-m", f"{args.min_length}", "-o", file_out_fastq] + [file_passing_fastq] + chunked_reads
        )
    logger.success("Done with joining")


if __name__ == "__main__":
    main()

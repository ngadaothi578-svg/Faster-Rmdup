# -*- coding: utf-8 -*-
"""UMI directed fuzzy deduplication grouped by (RNAME, POS), NOT RT barcode.

Python 3.x. Input must be a coordinate-sorted SAM file.
QNAME must use: RTbarcode,UMI[,other fields] (UMI is the second comma field).

For each (RNAME, POS) group:
  - collapse identical UMI strings into (count, representative SAM record);
  - count-sort UMI nodes by descending read count (fixed range 0..500);
  - find Hamming-distance-1 neighbors with a 2-bit hash index;
  - in descending count order, assign parent[i] = parent[j] for the first
    highest-count neighbor j satisfying reads[j] > 2 * reads[i] - 1;
  - output root SAM records and their accumulated read counts.

Uses batched multiprocessing and a bounded number of pending tasks, with
ordered result collection to retain SAM coordinate order and bounded RAM.
"""
import multiprocessing as mp
import sys
import time
from collections import deque

# Edit settings for multiprocessing here
WORKERS = 192
BATCH_SIZE = 128
PENDING_FACTOR = 2
PROGRESS_EVERY = 100000
MAX_READS = 500  # Bucket sort. Accepted umi reads: 0..500.

BASE = {'G': 0, 'A': 1, 'T': 2, 'C': 3}

if len(sys.argv) != 3:
    print('Usage: python3 HASH.py input.sorted.sam output.sam')
    sys.exit(1)

samfile = sys.argv[1]
output_file = sys.argv[2]

if samfile == output_file:
    raise ValueError('Input and output SAM files must differ')

def encode_umi(umi):
    """Return 2-bit integer, which makes comparing faster."""
    code = 0

    for base in umi:
        digit = BASE.get(base)
        code = (code << 2) | digit

    return code

class UMINode:
    __slots__ = ('umi', 'reads', 'samline', 'code')

    def __init__(self, umi, reads, samline):
        self.umi = umi
        self.reads = reads
        self.samline = samline
        self.code = encode_umi(umi)

def counting_sort_desc(nodes):
    """Count sort, one pass over nodes."""
    buckets = [None] * (MAX_READS + 1)
    highest = 0

    for node in nodes:
        count = node.reads

        if reads < 0 or reads > MAX_READS:
            raise ValueError('UMI read count %d is outside 0..%d' %
                            (reads, MAX_READS))

        if buckets[count] is None:
            buckets[count] = [node]

        else:
            buckets[count].append(node)

        if count > highest:
            highest = count
    # Scan only occupied value range.
    result = []

    for count in range(highest, -1, -1):

        if buckets[count] is not None:
            result.extend(buckets[count])

    return result

def hamming1_adjacency(nodes):
    """Adjacency lists, sorted by node index (descending by reads)."""
    index = {}

    #2-bit code may have variable meaning: G = 00 (0), GG = 00 00 (0), so we need to record Umi lengths.
    for i, node in enumerate(nodes):
            index[(len(node.umi), node.code)] = i #index ascending, reads decending.

    #initializing adjacency list
    graph = [[] for _ in nodes]

    for i, node in enumerate(nodes):
        code = node.code
        length = len(node.umi)
        neighbors = graph[i]

        for pos in range(length):          #ATCG, T is the 2nd base
            shift = 2 * (length - 1 - pos) #01 10 11 00, 
                                           #   ↑ T starts here
            old = (code >> shift) & 3      #01 10 & 3

            for new_base in range(4):

                if new_base == old:
                    continue

                candidate = code ^ ((old ^ new_base) << shift) #T -> C: old(10) ^ new_base(11) = 01 -> 01 00 00
                                                               #01 10 11 00 ^ 01 00 00 = 01 11 11 00 (ACCG)
                j = index.get((length, candidate))
    #Hamming distance does not support variable length UMIs.

                if j is not None:
                    neighbors.append(j)

        #Sort them in ascending order, so it becomes:
        #u1:1000 -> u2:700, u3:500, u4:300
        neighbors.sort()

    return graph

def process_group(records):
    """records: list of [umi, count, first_original_samline]."""
    if not records:
        return []

    if len(records) == 1:
        umi, reads, samline = records[0]
        check_read_count(reads)
        return [(samline, reads)]

    nodes = counting_sort_desc([UMINode(umi, reads, line)
                                for umi, reads, line in records])
    graph = hamming1_adjacency(nodes)
    parent = list(range(len(nodes)))

    for i, node in enumerate(nodes):
        for j in graph[i]:
            if nodes[j].reads > 2 * node.reads - 1:
                # Strictly higher abundance ensures j < i and its root is ready.
                parent[i] = parent[j] #Chain clustering
                break

    cluster_reads = [0] * len(nodes)

    for i, node in enumerate(nodes):
        cluster_reads[parent[i]] += node.reads

    return [(node.samline, cluster_reads[i])
            for i, node in enumerate(nodes) if parent[i] == i]

def grouped_sam(fh, out_sam):
    """Yield (key, exact-UMI-aggregated records, no-UMI records) in coordinate order.
    Because the input is already RNAME/POS-sorted, only one position group
    is kept in memory at a time. No RT-barcode grouping is performed.
    """
    current_key = None
    records = []             # first-seen order of unique UMIs
    umi_index = {}           # umi -> records index
    passthrough = []         # reads without valid UMI field are not discarded

    for line in fh:

        if line.startswith('@'):

            if current_key is not None:
                raise ValueError('SAM header encountered after alignments')

            out_sam.write(line)
            continue

        line = line.rstrip('\r\n')

        if not line:
            continue
            
        fields = line.split('\t', 4)

        if len(fields) < 4:
            raise ValueError('Malformed SAM line: %r' % (line[:120],))

        key = (fields[2], fields[3])   # (chrom_num, POS), NOT RTbarcode

        if current_key is not None and key != current_key:
            yield (current_key, records, passthrough)
            records = []
            umi_index = {}
            passthrough = []

        current_key = key
        qname_pieces = fields[0].split(',', 2)

        if len(qname_pieces) < 2 or not qname_pieces[1].strip():
            passthrough.append(line)
            continue

        umi = qname_pieces[1].strip().upper()
        j = umi_index.get(umi)

        if j is None:
            umi_index[umi] = len(records)
            records.append([umi, 1, line])
        else:
            records[j][1] += 1

    if current_key is not None:
        yield (current_key, records, passthrough)

def make_batches(group_iterator, BATCH_SIZE):
    batch = []
    for group in group_iterator:
        batch.append(group)
        if len(batch) == BATCH_SIZE:
            yield batch
            batch = []
    if batch:
        yield batch

def work_batch(batch):
    results = []
    for _key, records, passthrough in batch:
        families = process_group(records)
        for line in passthrough:
            families.append((line, 1))
        results.append(families)
    return results

def limited_ordered_map(pool, batches, max_pending):
    """Bound in-flight batches; preserve sorted input/output order."""
    pending = deque()
    for batch in batches:
        pending.append(pool.apply_async(work_batch, (batch,)))
        if len(pending) >= max_pending:
            yield pending.popleft().get()
    while pending:
        yield pending.popleft().get()

#Timer
started = time.time()
groups_processed = 0
representatives_written = 0
reads_kept_in_families = 0

with open(samfile, 'r') as fin:
    with open(output_file, 'w') as fout:
        with open(output_file + '.csv', 'w') as fcsv:

            groups = grouped_sam(fin, fout)
            batches = make_batches(groups, BATCH_SIZE)

            pool = mp.Pool(processes=WORKERS)

            try:
                for result_batch in limited_ordered_map(
                        pool, batches, WORKERS * PENDING_FACTOR):

                    for families in result_batch:
                        groups_processed += 1

                        for line, read_count in families:
                            fout.write(line + '\n')
                            fcsv.write('%d\n' % read_count)

                            representatives_written += 1
                            reads_kept_in_families += read_count

                        if (PROGRESS_EVERY and
                                groups_processed % PROGRESS_EVERY == 0):
                            sys.stderr.write(
                                '[progress] groups=%d reps=%d elapsed=%.1fs\n' % (
                                    groups_processed,
                                    representatives_written,
                                    time.time() - started
                                )
                            )

                pool.close()

            except BaseException:
                pool.terminate()
                raise

            finally:
                pool.join()

print('[done] groups=%d representatives=%d input_reads=%d time=%.2fs' % (
    groups_processed,
    representatives_written,
    reads_kept_in_families,
    time.time() - started
))
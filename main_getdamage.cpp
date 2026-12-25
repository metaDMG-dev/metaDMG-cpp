// gpl thorfinn@binf.ku.dk
#include <getopt.h>     // for optarg, getopt_long, optind, option
#include <htslib/hts.h> // for htsFormat, hts_opt_add, htsFile, hts_opt
#include <htslib/sam.h> // for sam_hdr_read, bam_hdr_destroy, bam_hdr_t
#include <zlib.h>       // for gzprintf, gzclose, gzopen

#include <cstdio>   // for fprintf, stderr, stdout
#include <cstdlib>  // for atoi, exit, free, calloc, malloc
#include <cstring>  // for strdup, strlen
#include <stdint.h> // for int32_t
#include <algorithm> // for find
#include <map>      // for map
#include <vector>   // for vector

#include "main_getdamage.h"
#include "ngsLCA.h"  // for gccontent, mean, var
#include "profile.h" // for damage, destroy_damage, triple
#include "shared.h"  // for bamRefId2tax

struct getdamage_args {
    int minLength;
    int printLength;
    int editdistMin;
    int editdistMax;
    double minAni;
    double maxAni;
    int maxdust;
    int best_as;
    char *refName;
    char *fname;
    int runmode;
    char *onam;
    char *acc2tax;
    int nthreads;
    int ignore_errors;
    int rlens_flat_out;
};

static int usage_getdamage(FILE *fp) {
    fprintf(fp, "\nUsage: metadamage getdamage [options] <in.bam>|<in.sam>|<in.cram>\n");
    fprintf(fp, "\nExample: ./metaDMG-cpp getdamage -l 10 -p 5 --threads 8 ../data/subs.sam\nOptions:\n");
    fprintf(fp, "  -n/--threads\t\t number of threads used for reading/writing (default: 4)\n");
    fprintf(fp, "  -f/--fasta\t\t reference genome (required with CRAM)\n");
    fprintf(fp, "  -l/--min_length\t minimum read length (default: 35)\n");
    fprintf(fp, "  --edit_dist_min\t minimum read edit distance (default: -1, disabled)\n");
    fprintf(fp, "  --edit_dist_max\t maximum read edit distance (default: -1, disabled)\n");
    fprintf(fp, "  --minAni/--min_ani\t minimum ANI from NM/read_length (default: -1, disabled)\n");
    fprintf(fp, "  --maxAni/--max_ani\t maximum ANI from NM/read_length (default: -1, disabled)\n");
    fprintf(fp, "  --maxdust\t\t maximum DUST score (0-100, default: -1 disabled)\n");
    fprintf(fp, "  --best_as\t\t 0/1: keep only best AS per read (ties kept, requires AS tag when enabled; default: 0)\n");
    fprintf(fp, "  -p/--print_length\t number of base pairs from read termini to estimate damage (default: 5)\n");
    fprintf(fp, "  -r/--run_mode\t\t 0: global estimate (default)\n\t\t\t 1: damage patterns per chr/scaffold contig (tid)\n\t\t\t 2: damage patterns per taxid (requires --acc2tax)\n");
    fprintf(fp, "  --acc2tax\t\t accession->taxid table (required in run_mode=2)\n");
    fprintf(fp, "  -i/--ignore_errors\t continue analyses even if there are errors.\n");
    fprintf(fp, "  -o/--out_prefix\t output prefix (default: meta)\n");
    fprintf(fp, "  -z/--rlens_flat_out\t make flat output of bins. Nice for computers\n");
    return 0;
}

static int write_getdamage_stats(char *onam,
                                 int runmode,
                                 bam_hdr_t *hdr,
                                 damage *dmg,
                                 std::map<int, std::vector<float> > &gcconts,
                                 std::map<int, std::vector<float> > &seqlens,
                                 std::map<int, size_t> &readcounts) {
    char buf[1024];
    snprintf(buf, 1024, "%s.stat.gz", onam);
    fprintf(stderr, "\t-> Outputting overall statistic in file: \"%s\"\n", buf);

    gzFile fpstat = NULL;
    if ((fpstat = gzopen(buf, "wb")) == NULL) {
      fprintf(stderr, "\t-> Error problem opening file %s will exit\n", buf);
      return 1;
    }
    gzprintf(fpstat, "taxid\tnalign\tnreads\tmean_len\tvar_len\tmean_gc\tvar_gc\tlca\trank\n");
    for (std::map<int, std::vector<float> >::iterator it = gcconts.begin(); it != gcconts.end(); it++) {
        std::map<int, triple>::iterator it2 = dmg->assoc.find(it->first);
        if (it2 == dmg->assoc.end()) {
          fprintf(stderr, "\t-> Error: iterator reached end in dmg->assoc, will exit\n");
          gzclose(fpstat);
          return 1;
        }
        std::map<int, std::vector<float> >::iterator it3 = seqlens.find(it->first);
        if (it3 == seqlens.end()) {
          fprintf(stderr, "\t-> Error: iterator reached end in seqlens (it3), will exit\n");
          gzclose(fpstat);
          return 1;
        }
        const size_t nreads = readcounts[it->first];
        if (runmode == 1)
          gzprintf(fpstat, "%s\t%zu\t%zu\t%f\t%f\t%f\t%f\tNA\tNA\n", sam_hdr_tid2name(hdr, it->first), it2->second.nalign, nreads, mean(it3->second), var(it3->second), mean(it->second), var(it->second));
        else if (runmode == 2)
          gzprintf(fpstat, "%d\t%zu\t%zu\t%f\t%f\t%f\t%f\tNA\tNA\n", it->first, it2->second.nalign, nreads, mean(it3->second), var(it3->second), mean(it->second), var(it->second));
        else
          gzprintf(fpstat, "global\t%zu\t%zu\t%f\t%f\t%f\t%f\tNA\tNA\n", it2->second.nalign, nreads, mean(it3->second), var(it3->second), mean(it->second), var(it->second));
    }

    gzclose(fpstat);
    return 0;
}

static int process_getdamage_reads(htsFile *fp,
                                   bam_hdr_t *hdr,
                                   bam1_t *b,
                                   damage *dmg,
                                   int minLength,
                                   int editMin,
                                   int editMax,
                                   double minAni,
                                   double maxAni,
                                   int maxdust,
                                   int best_as,
                                   int runmode,
                                   std::map<int, int> *ref2tax,
                                   std::map<int, std::vector<float> > &gcconts,
                                   std::map<int, std::vector<float> > &seqlens,
                                   std::map<int, size_t> &readcounts,
                                   const char *fname) {
    if (best_as != 0 && best_as != 1) {
        fprintf(stderr, "\t-> Error: best_as must be 0 or 1\n");
        return 1;
    }

    std::vector<bam1_t *> grouped_alignments;
    std::vector<int> grouped_refs;
    char *last_qname = NULL;

    auto flush_group = [&](void) -> int {
        if (grouped_alignments.empty())
            return 0;
        if (grouped_alignments.size() != grouped_refs.size()) {
            fprintf(stderr, "\t-> Error: grouped alignment/ref sizes do not match, will exit\n");
            return 1;
        }

        bool have_best = false;
        int best_as_val = 0;
        if (best_as == 1) {
            for (size_t i = 0; i < grouped_alignments.size(); i++) {
                uint8_t *as_tag = bam_aux_get(grouped_alignments[i], "AS");
                if (as_tag == NULL) {
                    fprintf(stderr, "\t-> Error: --best_as 1 but missing AS tag for read: %s, will exit\n",
                            bam_get_qname(grouped_alignments[i]));
                    return 1;
                }
                const int as_val = (int)bam_aux2i(as_tag);
                if (!have_best || as_val > best_as_val) {
                    best_as_val = as_val;
                    have_best = true;
                }
            }
        }

        // ids this read has already been counted for (a read counts once per id, however many alignments it has there)
        std::vector<int> counted_refs;
        for (size_t i = 0; i < grouped_alignments.size(); i++) {
            if (best_as == 1) {
                uint8_t *as_tag = bam_aux_get(grouped_alignments[i], "AS");
                const int as_val = (int)bam_aux2i(as_tag);
                if (as_val != best_as_val)
                    continue;
            }

            dmg->damage_analysis(grouped_alignments[i], grouped_refs[i], 1);
            if (std::find(counted_refs.begin(), counted_refs.end(), grouped_refs[i]) == counted_refs.end()) {
                counted_refs.push_back(grouped_refs[i]);
                readcounts[grouped_refs[i]]++;
            }

            float mygc = gccontent(grouped_alignments[i]);
            float mylen = grouped_alignments[i]->core.l_qseq;

            std::map<int, std::vector<float> >::iterator it = gcconts.find(grouped_refs[i]);
            if (it == gcconts.end()) {
                std::vector<float> tmp1;
                tmp1.push_back(mygc);
                gcconts[grouped_refs[i]] = tmp1;
                std::vector<float> tmp2;
                tmp2.push_back(mylen);
                seqlens[grouped_refs[i]] = tmp2;
            } else {
                if (it->second.size() < 1000000)
                    it->second.push_back(mygc);
                it = seqlens.find(grouped_refs[i]);
                if (it == seqlens.end()) {
                    fprintf(stderr, "\t-> Error: iterator reached end in seqlens, will exit\n");
                    return 1;
                }
                if (it->second.size() < 1000000)
                    it->second.push_back(mylen);
            }
        }

        for (size_t i = 0; i < grouped_alignments.size(); i++)
            bam_destroy1(grouped_alignments[i]);
        grouped_alignments.clear();
        grouped_refs.clear();
        return 0;
    };

    int ret;
    int skipper[4] = {3, 3, 3, 3};
    int missing_taxid_warns = 3;

    while ((ret = sam_read1(fp, hdr, b)) >= 0) {
        if (bam_is_unmapped(b)) {
            if (skipper[0])
                fprintf(stderr, "skipping: %s unmapped, this msg is printed: %d times more\n",
                        bam_get_qname(b), --skipper[0]);
            continue;
        }
        if (bam_is_failed(b)) {
            if (skipper[1])
                fprintf(stderr, "skipping: %s failed: flags=%d, this msg is printed: %d times more\n",
                        bam_get_qname(b), b->core.flag, --skipper[1]);
            continue;
        }
        if (b->core.l_qseq < minLength) {
            if (skipper[2])
                fprintf(stderr, "skipping: %s too short, this msg is printed %d times more \n",
                        bam_get_qname(b), --skipper[2]);
            continue;
        }
        if (maxdust != -1) {
            const int32_t dusts = (int32_t)(0.5 + dust_score_nt16(bam_get_seq(b), b->core.l_qseq, 64));
            if (dusts > maxdust)
                continue;
        }
        uint8_t *nm = bam_aux_get(b, "NM");
        if (nm != NULL) {
            const int thiseditdist = (int)bam_aux2i(nm);
            if (editMin != -1 && thiseditdist < editMin)
                continue;
            if (editMax != -1 && thiseditdist > editMax)
                continue;

            if (minAni != -1.0 || maxAni != -1.0) {
                if (b->core.l_qseq <= 0)
                    continue;
                const double ani = 1.0 - (((double)thiseditdist) / ((double)b->core.l_qseq));
                if (minAni != -1.0 && ani < minAni)
                    continue;
                if (maxAni != -1.0 && ani > maxAni)
                    continue;
            }
        }
        int whichref = 0;
        if (runmode == 1) {
            whichref = b->core.tid;
        } else if (runmode == 2) {
            if (ref2tax == NULL) {
                fprintf(stderr, "\t-> Error: run_mode=2 requires a ref2tax map, will exit\n");
                return 1;
            }
            std::map<int, int>::iterator taxit = ref2tax->find(b->core.tid);
            if (taxit == ref2tax->end()) {
                if (missing_taxid_warns > 0) {
                    fprintf(stderr, "skipping: %s refid=%d (%s) has no taxid in acc2tax map, this msg is printed: %d times more\n",
                            bam_get_qname(b), b->core.tid, sam_hdr_tid2name(hdr, b->core.tid), --missing_taxid_warns);
                }
                continue;
            }
            whichref = taxit->second;
        }

        char *qname = bam_get_qname(b);
        if (last_qname == NULL) {
            last_qname = strdup(qname);
        } else if (strcmp(last_qname, qname) != 0) {
            if (flush_group() != 0) {
                free(last_qname);
                for (size_t i = 0; i < grouped_alignments.size(); i++)
                    bam_destroy1(grouped_alignments[i]);
                return 1;
            }
            free(last_qname);
            last_qname = strdup(qname);
        }

        bam1_t *cpy = bam_init1();
        if (cpy == NULL || bam_copy1(cpy, b) == NULL) {
            fprintf(stderr, "\t-> Error: failed to copy alignment for read grouping, will exit\n");
            if (cpy)
                bam_destroy1(cpy);
            free(last_qname);
            for (size_t i = 0; i < grouped_alignments.size(); i++)
                bam_destroy1(grouped_alignments[i]);
            return 1;
        }
        grouped_alignments.push_back(cpy);
        grouped_refs.push_back(whichref);
    }

    if (ret < -1) {
        fprintf(stderr, "\t-> Error: sam_read1 failed for input file: %s (ret=%d)\n", fname, ret);
        if (last_qname)
            free(last_qname);
        for (size_t i = 0; i < grouped_alignments.size(); i++)
            bam_destroy1(grouped_alignments[i]);
        return 1;
    }

    if (flush_group() != 0) {
        if (last_qname)
            free(last_qname);
        for (size_t i = 0; i < grouped_alignments.size(); i++)
            bam_destroy1(grouped_alignments[i]);
        return 1;
    }
    if (last_qname)
        free(last_qname);

    return 0;
}

static void write_getdamage_outputs(const getdamage_args &args,
                                    bam_hdr_t *hdr,
                                    damage *dmg) {
    dmg->printit(stdout, args.printLength);
    (void)hdr;
    dmg->bwrite(args.onam, args.rlens_flat_out);
}

static getdamage_args init_getdamage_args() {
    getdamage_args args;
    args.minLength = 35;
    args.printLength = 5;
    args.editdistMin = -1;
    args.editdistMax = -1;
    args.minAni = -1.0;
    args.maxAni = -1.0;
    args.maxdust = -1;
    args.best_as = 0;
    args.refName = NULL;
    args.fname = NULL;
    args.runmode = 0;
    args.onam = strdup("meta");
    args.acc2tax = NULL;
    args.nthreads = 4;
    args.ignore_errors = 0;
    args.rlens_flat_out = 0;
    return args;
}

static int parse_getdamage_args(int argc, char **argv, getdamage_args &args) {
    static struct option lopts[] = {
        {"threads", required_argument, 0, 'n'},
        {"rlens_flat_out", required_argument, 0, 'z'},
        {"fasta", required_argument, 0, 'f'},
        {"min_length", required_argument, 0, 'l'},
        {"edit_dist_min", required_argument, 0, 1000},
        {"edit_dist_max", required_argument, 0, 1001},
        {"min_ani", required_argument, 0, 1002},
        {"max_ani", required_argument, 0, 1003},
        {"minAni", required_argument, 0, 1002},
        {"maxAni", required_argument, 0, 1003},
        {"maxdust", required_argument, 0, 1005},
        {"best_as", required_argument, 0, 1006},
        {"print_length", required_argument, 0, 'p'},
        {"run_mode", required_argument, 0, 'r'},
        {"acc2tax", required_argument, 0, 1004},
        {"ignore_errors", no_argument, 0, 'i'},
        {"out_prefix", required_argument, 0, 'o'},
        {"help", no_argument, 0, 'h'},
        {NULL, 0, NULL, 0}};

    optind = 1;

    int c;
    while ((c = getopt_long(argc, argv,
                            "iz:n:f:l:p:r:o:h",
                            lopts, NULL)) >= 0) {
      switch (c) {
      case 'i':
        args.ignore_errors = 1;
        break;
      case 'n':
        args.nthreads = atoi(optarg);
        break;
      case 'f':
        free(args.refName);
        args.refName = strdup(optarg);
        break;
      case 'z':
        args.rlens_flat_out = atoi(optarg);
        break;
      case 'l':
        args.minLength = atoi(optarg);
        break;
      case 'p':
        args.printLength = atoi(optarg);
        break;
      case 1000:
        args.editdistMin = atoi(optarg);
        break;
      case 1001:
        args.editdistMax = atoi(optarg);
        break;
      case 1002:
        args.minAni = atof(optarg);
        break;
      case 1003:
        args.maxAni = atof(optarg);
        break;
      case 1005:
        args.maxdust = atoi(optarg);
        break;
      case 1006:
        args.best_as = atoi(optarg);
        break;
      case 'r':
        args.runmode = atoi(optarg);
        break;
      case 1004:
        free(args.acc2tax);
        args.acc2tax = strdup(optarg);
        break;
      case 'o':
        free(args.onam);
        args.onam = strdup(optarg);
        break;
      case 'h':
        usage_getdamage(stdout);
        return 2;
      default:
        fprintf(stderr, "Never here: %s\n", optarg);
        return 1;
      }
    }

    if ((argc - optind) > 1) {
        fprintf(stderr, "\t-> Error: expected exactly one input alignment file\n");
        return 1;
    }

    if (optind < argc) {
        free(args.fname);
        args.fname = strdup(argv[optind]);
    }

    return 0;
}

static int open_getdamage_input(const getdamage_args &args,
                                htsFormat *dingding2,
                                htsFile *&fp,
                                bam1_t *&b,
                                bam_hdr_t *&hdr) {
    if (args.refName) {
      int lenlen = 10 + strlen(args.refName) + 1;
      char *ref = (char *)malloc(lenlen);
      snprintf(ref, lenlen, "reference=%s", args.refName);
      hts_opt_add((hts_opt **)&dingding2->specific, ref);
      free(ref);
    }

    fp = sam_open_format(args.fname, "r", dingding2);
    if (fp == NULL) {
        fprintf(stderr, "[%s] nonexistant file: %s\n", __FUNCTION__, args.fname);
        return 1;
    }

    b = bam_init1();
    if (b == NULL) {
      fprintf(stderr, "\t-> Error: failed to allocate BAM record\n");
      return 1;
    }
    hdr = sam_hdr_read(fp);
    if (hdr == NULL) {
      fprintf(stderr, "\t-> Hello Doctor! im afraid there is an error reading the header\n");
      return 1;
    }

    int checkIfSorted(char *str);
    if (checkIfSorted(hdr->text)) {
      fprintf(stderr, "Input alignment file is not sorted.");
      if (!args.ignore_errors)
        return 1;
    }

    return 0;
}

int main_getdamage(int argc, char **argv) {
    if (argc == 1)
        return usage_getdamage(stderr);

    int rc = 0;
    getdamage_args args = init_getdamage_args();
    htsFile *fp = NULL;
    bam1_t *b = NULL;
    bam_hdr_t *hdr = NULL;
    damage *dmg = NULL;
    std::map<int, int> *ref2tax = NULL;
    int2int errmap;
    std::map<int, std::vector<float> > gcconts;
    std::map<int, size_t> readcounts;
    std::map<int, std::vector<float> > seqlens;
    htsFormat *dingding2 = (htsFormat *)calloc(1, sizeof(htsFormat));

    rc = parse_getdamage_args(argc, argv, args);
    if (rc == 2) {
        rc = 0;
        goto cleanup;
    }
    if (rc != 0)
        goto cleanup;

    fprintf(stderr, "\t-> ./metaDMG-cpp refName: %s min_length: %d edit_dist_min: %d edit_dist_max: %d minAni: %f maxAni: %f maxdust: %d best_as: %d print_length: %d run_mode: %d out_prefix: %s acc2tax: %s nthreads: %d ignore_errors: %d rlens_flat_out: %d\n", args.refName ? args.refName : "NULL", args.minLength, args.editdistMin, args.editdistMax, args.minAni, args.maxAni, args.maxdust, args.best_as, args.printLength, args.runmode, args.onam, args.acc2tax ? args.acc2tax : "NULL", args.nthreads, args.ignore_errors, args.rlens_flat_out);
    if (args.fname == NULL) {
        rc = usage_getdamage(stderr);
        goto cleanup;
    }
    if (args.nthreads <= 0) {
        fprintf(stderr, "\t-> Error: threads must be greater than 0\n");
        rc = 1;
        goto cleanup;
    }
    if (args.printLength <= 0) {
        fprintf(stderr, "\t-> Error: print_length must be greater than 0\n");
        rc = 1;
        goto cleanup;
    }
    if (args.minLength < 0) {
        fprintf(stderr, "\t-> Error: min_length must be 0 or greater\n");
        rc = 1;
        goto cleanup;
    }
    if (args.editdistMin < -1) {
        fprintf(stderr, "\t-> Error: edit_dist_min must be -1 or greater\n");
        rc = 1;
        goto cleanup;
    }
    if (args.editdistMax < -1) {
        fprintf(stderr, "\t-> Error: edit_dist_max must be -1 or greater\n");
        rc = 1;
        goto cleanup;
    }
    if (args.editdistMin != -1 && args.editdistMax != -1 && args.editdistMin > args.editdistMax) {
        fprintf(stderr, "\t-> Error: edit_dist_min cannot be greater than edit_dist_max\n");
        rc = 1;
        goto cleanup;
    }
    if (args.minAni < -1.0 || args.minAni > 1.0) {
        fprintf(stderr, "\t-> Error: minAni/min_ani must be -1 (disabled) or between 0 and 1\n");
        rc = 1;
        goto cleanup;
    }
    if (args.maxAni < -1.0 || args.maxAni > 1.0) {
        fprintf(stderr, "\t-> Error: maxAni/max_ani must be -1 (disabled) or between 0 and 1\n");
        rc = 1;
        goto cleanup;
    }
    if (args.minAni != -1.0 && args.maxAni != -1.0 && args.minAni > args.maxAni) {
        fprintf(stderr, "\t-> Error: minAni/min_ani cannot be greater than maxAni/max_ani\n");
        rc = 1;
        goto cleanup;
    }
    if (args.maxdust < -1 || args.maxdust > 100) {
        fprintf(stderr, "\t-> Error: maxdust must be -1 (disabled) or between 0 and 100\n");
        rc = 1;
        goto cleanup;
    }
    if (args.best_as != 0 && args.best_as != 1) {
        fprintf(stderr, "\t-> Error: best_as must be 0 or 1\n");
        rc = 1;
        goto cleanup;
    }
    if (args.runmode != 0 && args.runmode != 1 && args.runmode != 2) {
        fprintf(stderr, "\t-> Error: run_mode must be 0, 1 or 2\n");
        rc = 1;
        goto cleanup;
    }
    if (args.runmode == 2 && args.acc2tax == NULL) {
        fprintf(stderr, "\t-> Error: run_mode 2 requires --acc2tax FILE\n");
        rc = 1;
        goto cleanup;
    }

    rc = open_getdamage_input(args, dingding2, fp, b, hdr);
    if (rc != 0)
      goto cleanup;

    if (args.runmode == 2) {
      char tempfolder[] = "./";
      ref2tax = bamRefId2tax(hdr, args.acc2tax, args.fname, errmap, tempfolder, 0, NULL, NULL);
      if (ref2tax == NULL || ref2tax->size() == 0) {
        fprintf(stderr, "\t-> Error: could not build refid->taxid map from --acc2tax %s\n", args.acc2tax);
        rc = 1;
        goto cleanup;
      }
      fprintf(stderr, "\t-> run_mode=2 loaded %lu ref->taxid mappings\n", ref2tax->size());
    }

    dmg = new damage(args.printLength, args.nthreads, 0);
    rc = process_getdamage_reads(fp, hdr, b, dmg, args.minLength, args.editdistMin, args.editdistMax, args.minAni, args.maxAni, args.maxdust, args.best_as, args.runmode, ref2tax, gcconts, seqlens, readcounts, args.fname);
    if (rc != 0)
      goto cleanup;

    write_getdamage_outputs(args, hdr, dmg);
    rc = write_getdamage_stats(args.onam, args.runmode, hdr, dmg, gcconts, seqlens, readcounts);
    if (rc != 0)
      goto cleanup;
cleanup:
    if (hdr)
      sam_hdr_destroy(hdr);
    if (b)
      bam_destroy1(b);
    if (fp)
      sam_close(fp);
    if (dmg)
      destroy_damage(dmg);
    if (ref2tax)
      delete ref2tax;
    if (args.fname)
      free(args.fname);
    if (args.onam)
      free(args.onam);
    if (args.acc2tax)
      free(args.acc2tax);
    if (args.refName)
      free(args.refName);
    if (dingding2)
      free(dingding2);
    return rc;
}

#include "ngsLCA_cli.h"

#include <htslib/hts.h>  // for hts_open
#include <pthread.h>     // for pthread_mutex_lock, pthre...
#include <pthread.h>
#include <stdio.h>    // for fprintf, stderr, NULL
#include <stdlib.h>   // for free, atoi, atof, calloc
#include <string.h>   // for strdup, strtok, strcpy
#include <strings.h>  // for strcasecmp
#include <time.h>     // for time, time_t
#include <unistd.h>   // for isatty

#include <map>  // for operator!=, map<>::iterator

pars *pars_init() {
    pars *p = (pars *)calloc(1, sizeof(pars));
    p->htsfile = strdup("CHL_155_12485.sort.bam");
    p->acc2taxfile = strdup("nucl_gb.accession2taxid.gz");
    p->filteredAcc2taxfile = NULL;
    p->mergedfile = NULL;
    p->delnodesfile = NULL;
    p->namesfile = strdup("names.dmp.gz");
    p->nodesfile = strdup("nodes.dmp.gz");
    p->hts = NULL;
    p->header = NULL;
    p->editdistMin = -1;
    p->editdistMax = -1;
    p->best_as = 0;
    p->maxdust = -1;
    p->simscoreLow = 0;
    p->simscoreHigh = 1;
    p->fp1 = p->fp2 = p->fp_lcadist = Z_NULL;
    p->outnames = strdup("outnames");
    p->minmapq = 0;
    p->discard = 516;  // discard unmapped and read fail
    p->minlength = -1;
    p->charref2taxid = NULL;
    p->lca_rank = strdup("species");
    p->norank2species = 0;
    p->skipnorank = 1;
    p->howmany = 5;
    p->usedreads_sam = NULL;
    p->famout_sam = NULL;
    p->fixdb = 1;
    p->fixdb_explicit = 0;
    p->nthreads = 4;
    p->weighttype = 1;
    p->tempfolder = strdup("");
    p->ignore_errors = 0;
    p->useDump = 0;
    p->maxreads = -1;
    p->rlens_flat_out = 0;
    return p;
}

void pars_free(pars *p) {
    gzclose(p->fp1);
    gzclose(p->fp2);
    gzclose(p->fp_lcadist);
    //gzclose(p->fp3);

    if (p->header)
        sam_hdr_destroy(p->header);
    free(p->outnames);
    free(p->lca_rank);
    free(p->htsfile);
    free(p->acc2taxfile);
    free(p->mergedfile);
    free(p->delnodesfile);
    free(p->namesfile);
    free(p->nodesfile);
    free(p->tempfolder);
    free(p);
}


static int header_has_tag_in_first_line(const char *header, const char *tag) {
  const char *line_end = strchr(header, '\n');
  const size_t tag_len = strlen(tag);
  const char *match = header;

  while ((match = strstr(match, tag)) != NULL) {
    const char *after_tag = match + tag_len;
    if ((!line_end || match < line_end) &&
        (match == header || match[-1] == '\t') &&
        (after_tag == line_end || *after_tag == '\t' || *after_tag == '\0'))
      return 1;
    match = after_tag;
  }
  return 0;
}

int checkIfSorted(char *str){
  
  //check if proper header exists
  if(strncmp(str,"@HD",3)!=0){
    fprintf(stderr,"\t-> We require a proper header starting with @HD for metadamage\n");
    fprintf(stderr,"\t-> We observed: \'%.10s\' will exit\n",str);
    return 1;
  }
  // Alignments must be grouped by read name. SAM permits this to be declared
  // either as a queryname sort order or as GO:query grouping.
  if (!header_has_tag_in_first_line(str, "SO:queryname") &&
      !header_has_tag_in_first_line(str, "GO:query")) {
    fprintf(stderr,"\t-> ERROR: We require alignments to be grouped by read name (SO:queryname or GO:query), will exit\n");
    return 3;
  }
  return 0;
}


void *read_header_thread(void *ptr) {
    time_t t = time(NULL);
    pars *p = (pars *)ptr;
    fprintf(stderr, "\t-> [thread1] Will read header\n");
    p->hts = hts_open(p->htsfile, "r");
    p->header = sam_hdr_read(p->hts);
    if(p->header==NULL){
      fprintf(stderr,"\t-> Problem reading header from file\n");
      exit(1);
    }

    if(checkIfSorted(p->header->text)){
      fprintf(stderr, "Input alignment file is not sorted.");
      if(!p->ignore_errors)
	exit(1);
    }
  
    fprintf(stderr, "\t-> [thread1] Done reading header: %.2f sec, header contains: %d \n", (float)(time(NULL) - t), p->header->n_targets);
    return NULL;
}

char2int *ass2bin(const char *fname, int redo) {
    const char *CONSTNAME = "delmeme.bin";
    gzFile FP = Z_NULL;
    char2int *cm = new char2int;
    // redo=1;
    // load binary representation
    if (redo == 0 && fexists(CONSTNAME)) {
        time_t t = time(NULL);
        fprintf(stderr, "\t-> [thread2] reading binary represenation\n");
        FP = gzopen(CONSTNAME, "rb");
        int key_l;

        while (sizeof(int) == gzread(FP, &key_l, sizeof(int))) {
            char *key = (char *)calloc(key_l + 1, sizeof(char));
	    key_l = gzread(FP, key, key_l);
	    if (key_l <= 0) {
	      fprintf(stderr, "\t-> Error: failed to read key with gzread, will exit\n");
	      exit(1);
	    }

	    int val;
            if (gzread(FP, &val, sizeof(int)) != sizeof(int)) {
	      fprintf(stderr, "\t-> Error: failed to read expected number of bytes for int value with gzread, will exit\n");
	      exit(1);
	    }
            if (cm->find(key) != cm->end()) {
                fprintf(stderr, "\t-> Duplicate entries found \'%s\'\n", key);
            } else
                (*cm)[key] = val;
        }
        fprintf(stderr, "\t-> [thread2] Done reading binary representation: %.2f sec\n", (float)(time(NULL) - t));

    } else {
        FP = gzopen(CONSTNAME, "wb");

        gzFile gz = Z_NULL;
        gz = gzopen(fname, "rb");
        if (gz == Z_NULL) {
            fprintf(stderr, "\t-> Problems opening file: \'%s\'\n", fname);
            exit(0);
        }
        char buf[4096];
        int at = 0;
        char buf2[4096];
        extern int SIG_COND;
        gzgets(gz, buf, 4096);  // skip header
        while (SIG_COND && gzgets(gz, buf, 4096)) {
            if (!((at++ % 100000)))
                if (isatty(fileno(stderr)))
                    fprintf(stderr, "\r\t-> At linenr: %d in \'%s\'      ", at, fname);
            strcpy(buf2, buf);
            strtok(buf, "\t\n ");
            char *key = strtok(NULL, "\t\n ");
            int val = atoi(strtok(NULL, "\t\n "));
            if (FP) {
                int key_l = strlen(key);
                gzwrite(FP, &key_l, sizeof(int));
                gzwrite(FP, key, key_l);
                gzwrite(FP, &val, sizeof(int));
		if(0)
		  fprintf(stderr, "key_l: %d key:%s val:%d\n", key_l, key, val);
            }
            if (cm->find(key) != cm->end())
                fprintf(stderr, "\t-> Duplicate entries found \'%s\'\n", key);
            (*cm)[strdup(key)] = val;
        }
    }

    if (FP)
        gzclose(FP);

    fprintf(stderr, "\n");
    fprintf(stderr, "\t-> [%s] Number of entries to use from accesion to taxid: %lu\n", fname, cm->size());
    return cm;
}

pars *get_pars(int argc, char **argv) {

    pars *p = pars_init();
    if (argc % 2) {
        fprintf(stderr, "\t-> Must supply arguments in the form -pattern value\n");
        free(p);
        return NULL;
    }

    int make_used_reads = 1;
    int make_famout_reads = 1;

    while (*argv) {
        char *key = *argv;
        char *val = *(++argv);
        //    fprintf(stderr,"key: %s val: %s\n",key,val);
        if (!strcasecmp("--bam", key)) {
            free(p->htsfile);
            p->htsfile = strdup(val);
        } else if (!strcasecmp("--names", key)) {
            free(p->namesfile);
            p->namesfile = strdup(val);
        } else if (!strcasecmp("--nodes", key)) {
            free(p->nodesfile);
            p->nodesfile = strdup(val);
        } else if (!strcasecmp("--acc2tax", key)) {
            free(p->acc2taxfile);
            p->acc2taxfile = strdup(val);
        } else if (!strcasecmp("--filtered_acc2tax", key)) {
            p->filteredAcc2taxfile = strdup(val);
        } else if (!strcasecmp("--merged", key)) {
            free(p->mergedfile);
            p->mergedfile = strdup(val);
        } else if (!strcasecmp("--delnodes", key)) {
            free(p->delnodesfile);
            p->delnodesfile = strdup(val);
        } else if (!strcasecmp("--edit_dist_min", key))
            p->editdistMin = atoi(val);
        else if (!strcasecmp("--edit_dist_max", key))
            p->editdistMax = atoi(val);
        else if (!strcasecmp("--best_as", key))
            p->best_as = atoi(val);
        else if (!strcasecmp("--maxdust", key))
            p->maxdust = atoi(val);
        else if (!strcasecmp("--min_mapq", key))
            p->minmapq = atoi(val);
        else if (!strcasecmp("--min_length", key))
            p->minlength = atoi(val);
        else if (!strcasecmp("--sim_score_low", key))
            p->simscoreLow = atof(val);
	else if (!strcasecmp("--sim_score_high", key))
            p->simscoreHigh = atof(val);
        else if (!strcasecmp("--minAni", key) || !strcasecmp("--min_ani", key))
            p->simscoreLow = atof(val);
        else if (!strcasecmp("--maxAni", key) || !strcasecmp("--max_ani", key))
            p->simscoreHigh = atof(val);
        else if (!strcasecmp("--lca_rank", key)) {
            free(p->lca_rank);
            p->lca_rank = strdup(val);
        } else if (!strcasecmp("--out", key) || !strcasecmp("--out_prefix", key)) {
            free(p->outnames);
            p->outnames = strdup(val);
        } else if (!strcasecmp("--fix_ncbi", key) || !strcasecmp("--fix-ncbi", key)) {
            p->fixdb = atoi(val);
            p->fixdb_explicit = 1;
            fprintf(stderr, "\t-> Warning: --fix_ncbi is deprecated; use --merged and --delnodes from the same NCBI taxdump instead.\n");
        }
        else if (!strcasecmp("--discard", key))
            p->discard = atoi(val);
        else if (!strcasecmp("--how_many", key))
            p->howmany = atoi(val);
	 else if (!strcasecmp("--maxreads", key))
            p->maxreads = atol(val);
        else if (!strcasecmp("--used_reads", key))
            make_used_reads = atoi(val);
	else if (!strcasecmp("--famout", key))
            make_famout_reads = atoi(val);
        else if (!strcasecmp("--no_rank2species", key))
            p->norank2species = atoi(val);
        else if (!strcasecmp("--skip_no_rank", key))
            p->skipnorank = atoi(val);
        else if (!strcasecmp("-n", key) || !strcasecmp("--threads", key))
            p->nthreads = atoi(val);
        else if (!strcasecmp("--weight_type", key))
            p->weighttype = atoi(val);
	else if (!strcasecmp("--useDump", key))
	    p->useDump = atoi(val);
	else if (!strcasecmp("--ignore_errors", key)||!strcasecmp("-i", key))
	    p->ignore_errors = atoi(val);
	else if (!strcasecmp("--rlens_flat_out", key)||!strcasecmp("-rfo", key))
	  p->rlens_flat_out = atoi(val);
        else if (!strcasecmp("--temp", key)) {
            free(p->tempfolder);
            p->tempfolder = strdup(val);
        } else {
            fprintf(stderr, "\t Unknown parameter key:%s val:%s\n", key, val);
            free(p);
            return NULL;
        }

        ++argv;
    }

    if (!p->fixdb_explicit && (p->mergedfile != NULL || p->delnodesfile != NULL)) {
        p->fixdb = 0;
        fprintf(stderr, "\t-> Using --merged/--delnodes; disabling deprecated default --fix_ncbi corrections.\n");
    }
    pthread_t thread1;

    if(pthread_create(&thread1, NULL, read_header_thread, (void *)p) != 0){
      fprintf(stderr,"\t-> Problem creating read_header_thread, will exit\n");
      exit(1);
    }

    char buf[1024];
    snprintf(buf, 1024, "%s.lca.gz", p->outnames);
    fprintf(stderr, "\t-> Will output lca results in file:\t\t\'%s\'\n", buf);
    p->fp1 = gzopen(buf, "wb");
    if (!p->fp1) {
      fprintf(stderr, "\t-> Error: p->fp1 is NULL (file pointer not initialized), will exit\n");
      exit(1);
    }
    snprintf(buf, 1024, "%s.stat.gz", p->outnames);
    fprintf(stderr, "\t-> Will output lca distribution in file:\t\t\'%s\'\n", buf);
    p->fp_lcadist = NULL;
    p->fp_lcadist = gzopen(buf, "wb");
    if (!p->fp_lcadist) {
      fprintf(stderr, "\t-> Error: p->fp_lcadist is NULL (file pointer not initialized), will exit\n");
      exit(1);
    }
    snprintf(buf, 1024, "%s.wlca.gz", p->outnames);
    fprintf(stderr, "\t-> Will output lca weight in file:\t\t\'%s\'\n", buf);
    //  p->fp2 = gzopen(buf,"wb");
#if 0
    snprintf(buf, 1024, "%s.log", p->outnames);
    fprintf(stderr, "\t-> Will output log info (problems) in file:\t\'%s\'\n", buf);
    p->fp3 = fopen(buf, "wb");
    if (!p->fp3) {
      fprintf(stderr, "\t-> Error: p->fp3 is NULL (file pointer not initialized), will exit\n");
      exit(1);
    }
#endif
    if (make_used_reads) {
        snprintf(buf, 1024, "%s.usedreads.bam", p->outnames);
        fprintf(stderr, "\t-> Will output the reads that are used for damage file:\t\'%s\'\n", buf);
        p->usedreads_sam = strdup(buf);
    }
    if (make_famout_reads) {
      snprintf(buf, 1024, "%s.famoutreads.bam", p->outnames);
      fprintf(stderr, "\t-> Will output the reads that has lca below family :\t\'%s\'\n", buf);
      p->famout_sam = strdup(buf);
    }
    if (pthread_join(thread1, NULL) != 0) {
      fprintf(stderr, "\t-> Problem joining read_header_thread, will exit\n");
      exit(1);
    }
    return p;
}

void print_pars(FILE *fp, pars *p) {
    fprintf(fp, "\t-> --bam\t%s\n", p->htsfile);
    fprintf(fp, "\t-> --names\t%s\n", p->namesfile);
    fprintf(fp, "\t-> --nodes\t%s\n", p->nodesfile);
    fprintf(fp, "\t-> --acc2tax\t%s\n", p->acc2taxfile);
    fprintf(fp, "\t-> --merged\t%s\n", p->mergedfile ? p->mergedfile : "NULL");
    fprintf(fp, "\t-> --delnodes\t%s\n", p->delnodesfile ? p->delnodesfile : "NULL");
    fprintf(fp, "\t-> --edit_dist_min\t%d\n", p->editdistMin);
    fprintf(fp, "\t-> --edit_dist_max\t%d\n", p->editdistMax);
    fprintf(fp, "\t-> --best_as\t%d\n", p->best_as);
    fprintf(fp, "\t-> --maxdust\t%d\n", p->maxdust);
    fprintf(fp, "\t-> --min_mapq\t%d\n", p->minmapq);
    fprintf(fp, "\t-> --min_length\t%d\n", p->minlength);
    fprintf(fp, "\t-> --sim_score_low\t%f\n", p->simscoreLow);
    fprintf(fp, "\t-> --sim_score_high\t%f\n", p->simscoreHigh);
    fprintf(fp, "\t-> --minAni\t%f\n", p->simscoreLow);
    fprintf(fp, "\t-> --maxAni\t%f\n", p->simscoreHigh);
    fprintf(fp, "\t-> --out_prefix\t%s\n", p->outnames);
    fprintf(fp, "\t-> --lca_rank\t%s\n", p->lca_rank);
    fprintf(fp, "\t-> --fix_ncbi\t%d\n", p->fixdb);
    fprintf(fp, "\t-> --how_many\t%d\n", p->howmany);
    fprintf(fp, "\t-> --no_rank2species\t%d\n", p->norank2species);
    fprintf(fp, "\t-> --threads\t%d\n", p->nthreads);
    fprintf(fp, "\t-> --weight_type\t%d\n", p->weighttype);
    fprintf(fp, "\t-> --ignore_errors\t%d\n", p->ignore_errors);
    fprintf(fp, "\t-> --temp\t%s\n", p->tempfolder);
    fprintf(fp, "\t-> --filtered_acc2tax\t%s\n", p->filteredAcc2taxfile);
    fprintf(fp, "\t-> --rlens_flat_out\t%d\n", p->rlens_flat_out);
}

#ifdef __WITH_MAIN__
int main(int argc, char **argv) {
    pars *p = get_pars(--argc, ++argv);
    if (!p) {
      fprintf(stderr, "\t-> Error: get_pars returned NULL, will exit\n");
      exit(1);
    }
    print_pars(stdout, p);
}
#endif

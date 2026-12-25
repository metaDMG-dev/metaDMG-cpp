int mod_in[] = {1649555, 1401172, 1582271, 374764, 242716, 1793725, 292451, 38298, 63403, 67357, 163247, 328623, 356150, 502130, 545877, 996989, 996990, 1086724, 1169024, 1576640, 1769757, 1802981, 1811974, 1955118};
int mod_out[] = {1333996, 1333996, 1582270, 1914213, 1917265, 1915309, 263865, 2801, 1916091, 285450, 1762941, 1916091, 157727, 1932322, 376133, 1762939, 1762946, 430531, 1169025, 1247960, 1769758, 1708715, 1708715, 1925741};

#include <htslib/hts.h>  // for htsFormat, seq_nt16_str
#include <htslib/sam.h>  // for bam1_t, bam1_core_t, sam_write1
#include <signal.h>      // for sigaction, sigemptyset
#include <stdint.h>      // for uint8_t
#include <strings.h>     // for strcasecmp
#include <sys/signal.h>  // for sigaction, SIGINT, SIGPIPE, sa_...
#include <time.h>        // for time, time_t
#include <zlib.h>        // for gzprintf, gzFile

#include <algorithm>
#include <cmath>    // for pow
#include <cstdio>   // for fprintf, stderr, NULL, FILE
#include <cstdlib>  // for free, exit, calloc
#include <cstring>  // for strdup, strlen, strcmp
#include <map>      // for __map_iterator, operator!=, ope...
#include <vector>   // for vector, __vector_base<>::value_...

#include "ngsLCA_cli.h"  // for pars, get_pars, pars_free, prin...
#include "profile.h"     // for damage, destroy_damage, bam_is_...
#include "rank2level.h"  // built-in taxonomic rank levels
#include "shared.h"      // for queue, bamRefId2tax, destroy_queue
#include "types.h"       // for int2int, int2char, char2int
#include "version.h"     // for METADAMAGE_VERSION

extern int SIG_COND;  // if we catch signal then quit program nicely
int VERBOSE = 1;
int really_kill = 3;
int2int errmap;
void handler(int s) {
    if (VERBOSE)
      fprintf(stderr, "\n\t-> Caught SIGNAL (%d): Will try to exit nicely (no more threads are created.\n\t\t\t  We will wait for the current threads to finish)\n", s);

    if (--really_kill != 3)
        fprintf(stderr, "\n\t-> If you really want ./ngsLCA to exit uncleanly ctrl+c: %d more times\n", really_kill + 1);
    fflush(stderr);
    if (!really_kill)
        exit(0);
    VERBOSE = 0;
    SIG_COND = 0;
}
// bit of a hang and counter intuitive
/*
  We associate a intrank to each char*rank, the value will be the intrank for the key which is the lcarank that we use of the classification.
*/
char2int setlevels(int norank2species, char *key, int &value, int &family_level) {
    char2int c2i;
    value = -1;
    family_level = -1;
    for (int i = 0; i < RANK_LEVELS_COUNT; ++i) {
        const char *rank_name = RANK_LEVELS[i].name;
        int rank_value = RANK_LEVELS[i].level;
        c2i[strdup(rank_name)] = rank_value;
        if (strcmp(key, rank_name) == 0)
            value = rank_value;
        if (strcmp("family", rank_name) == 0)
            family_level = rank_value;
    }
    if (value == -1) {
        fprintf(stderr, "\t-> Unknown level defined for -lca_rank: %s\n", key);
        exit(0);
    }
    if (norank2species) {
      char species_name[] = "species";
      char2int::iterator it = c2i.find(species_name);
      if (it == c2i.end()) {
	fprintf(stderr, "\t-> Error: iterator reached end in c2i, will exit\n");
	exit(1);
      }
      c2i[strdup("no rank")] = it->second;
    }
    fprintf(stderr, "\t-> Number of entries with level information: %lu \n", c2i.size());
    return c2i;
}

int2int rank2level(int2char &i2c, int norank2species, char *key, int &value, int &family_level) {
    char2int c2i = setlevels(norank2species, key, value, family_level);
    if (family_level == -1) {
        fprintf(stderr, "\t-> Rank level file does not define family\n");
        exit(1);
    }
    int2int ref2tax;
    for (int2char::iterator it = i2c.begin(); it != i2c.end(); it++) {
        int key = -1;
        char2int::iterator it2 = c2i.find(it->second);
        if (it2 != c2i.end())
            key = it2->second;
        else {
            if (strcmp(it->second, "no rank") != 0)
                fprintf(stderr, "\t-> Problem finding level for rank: %s\n", it->second);
        }
        ref2tax[it->first] = key;
    }
    for (char2int::iterator it = c2i.begin(); it != c2i.end(); it++)
        free(it->first);
    return ref2tax;
}

// we are threading so we want make a nice signal handler for ctrl+c
void catchkill() {
    struct sigaction sa;
    sigemptyset(&sa.sa_mask);
    sa.sa_flags = 0;
    sa.sa_handler = handler;
    sigaction(SIGPIPE, &sa, 0);
    sigaction(SIGINT, &sa, 0);
}

int2int specWeight;    // Number of reads that map uniquely to a species.
int2int i2i_missing;   // contains counter of missing hits for each taxid that doesnt exists in acc2taxid
char2int c2i_missing;  // contains counter of missing hits for each taxid that doesnt exists in acc2taxid

void mod_db(int *in, int *out, int2int &parent, int2char &rank, int2char &name_map, int2int *ref2tax) {
    int2int::iterator iti;
    int2char::iterator itc;
    for (int i = 0; i < 24; i++) {
        if (parent.count(out[i]) != 1) {
            fprintf(stderr, "\t-> Legacy --fix_ncbi correction cannot be applied to this taxonomy dump\n");
            exit(0);
        }
        iti = parent.find(in[i]);
        if (iti != parent.end()) {
            int oldval_int = iti->second;
            parent.erase(iti);
            parent[out[i]] = oldval_int;
        }
        itc = rank.find(in[i]);
        if (itc != rank.end()) {
            char *oldval_char = itc->second;
            rank.erase(itc);
            rank[out[i]] = oldval_char;
        }
        name_map[in[i]] = strdup("satan");//possible leak
	for (int2int::iterator it = ref2tax->begin(); it != ref2tax->end(); it++)
	  if (it->second == in[i])
	    it->second = out[i];
    }
}

int nodes2root(int taxa, int2int &parent) {
    int dist = 0;
    while (taxa != 1) {
        int2int::iterator it = parent.find(taxa);
        taxa = it->second;
        dist++;
    }
    return dist;
}

int2int dist2root;

float mean(std::vector<float> &vec) {
  if(vec.empty()){
    fprintf(stderr,"mean called with empty vector\n");
    exit(1);
  }
  float tmp = vec[0];
  for (size_t i = 1; i < vec.size(); i++)
    tmp += vec[i];
  return tmp / vec.size();
}

int varinfo = 1;
float var(std::vector<float> &vec) {
    if (vec.size() <= 1) {
        if (varinfo == 1) {
            fprintf(stderr, "\t-> Calculation of variance is only defined for >1 datapoints (this message is only printed once)\n");
            varinfo = 0;
        }
        return 0.0;
    }
    float mea = mean(vec);
    float tmp = 0;
    for (size_t i = 0; i < vec.size(); i++)
        tmp += pow(vec[i] - mea, 2);

    return tmp / (vec.size() - 1);
}

// int2int lcadist;
typedef struct {
    size_t nreads;
    std::vector<float> readlengths;
    std::vector<float> gccontents;
    std::vector<float> dustscores;
    std::vector<float> nspecies;
} lcatriplet;

std::map<int, lcatriplet> lcastat;

void adder(int taxid, int readlengths, float gccontent, float dustscore, float nspec) {
    std::map<int, lcatriplet>::iterator it = lcastat.find(taxid);
    if (it == lcastat.end()) {
        lcatriplet tmp;
        tmp.nreads = 1;
        tmp.readlengths.push_back(readlengths);
        tmp.gccontents.push_back(gccontent);
        tmp.dustscores.push_back(dustscore);
        tmp.nspecies.push_back(nspec);
        lcastat[taxid] = tmp;
    } else {
        it->second.nreads = it->second.nreads + 1;
        it->second.readlengths.push_back(readlengths);
        it->second.gccontents.push_back(gccontent);
        it->second.dustscores.push_back(dustscore);
        it->second.nspecies.push_back(nspec);
    }
}
int do_lca(std::vector<int> &taxids, int2int &parent) {
    //  fprintf(stderr,"\t-> [%s] with number of taxids: %lu\n",__func__,taxids.size());
  if (taxids.size() == 0) {
    fprintf(stderr, "\t-> Error: taxids vector is empty, will exit\n");
    exit(1);
  }
    if (taxids.size() == 1) {
        int taxa = taxids[0];
        if (parent.count(taxa) == 0) {
            fprintf(stderr, "\t-> Problem finding taxaid: %d will skip\n", taxa);
            taxids.clear();
            return -1;
        }

        taxids.clear();
        return taxa;
    }

    int2int counter;
    for (size_t i = 0; i < taxids.size(); i++) {
        int taxa = taxids[i];
        while (1) {
            //      fprintf(stderr,"taxa:%d\n",taxa);
            int2int::iterator it = counter.find(taxa);
            if (it == counter.end()) {
                //	fprintf(stderr,"taxa: %d is new will plugin\n",taxa);
                counter[taxa] = 1;
            } else
                it->second = it->second + 1;
            it = parent.find(taxa);

            if (it == parent.end()) {
                int2int::iterator it = errmap.find(taxa);
                if (it == errmap.end()) {
                    fprintf(stderr, "\t-> Problem finding parent of :%d\n", taxa);

                    errmap[taxa] = 1;
                } else
                    it->second = it->second + 1;
                taxids.clear();
                return -1;
            }

            if (taxa == it->second)  //<- catch root
                break;
            taxa = it->second;
        }
    }
    //  fprintf(stderr,"counter.size():%lu\n",counter.size());
    // now counts contain how many time a node is traversed to the root
    int2int dist2root;
    for (int2int::iterator it = counter.begin(); it != counter.end(); it++)
      if (it->second ==(int) taxids.size())
            dist2root[nodes2root(it->first, parent)] = it->first;
    for (int2int::iterator it = dist2root.begin(); 0 && it != dist2root.end(); it++)
        fprintf(stderr, "%d\t->%d\n", it->first, it->second);
    taxids.clear();
    if (!dist2root.empty())
        return (--dist2root.end())->second;
    else {
        fprintf(stderr, "\t-> Happens\n");
        return -1;
    }
}

void print_chain1(kstring_t *kstr, int taxa, int2char &rank, int2char &name_map,char sep) {
    int2char::iterator it1 = name_map.find(taxa);
    int2char::iterator it2 = rank.find(taxa);
    if (it1 == name_map.end() || it2 == rank.end()) {
        fprintf(stderr, "taxa: %d name:%s rank:%s doesnt exists will exit\n",
                taxa,
                it1 != name_map.end() ? it1->second : "<missing-name>",
                it2 != rank.end() ? it2->second : "<missing-rank>");
        exit(1);
    }
    ksprintf(kstr, "%c%d:\"%s\":\"%s\"",sep, taxa, it1->second, it2->second);
}

void print_rank(FILE *fp, int taxa, int2char &rank) {
    int2char::iterator it2 = rank.find(taxa);
    if (it2 == rank.end()) {
      fprintf(stderr, "\t-> Error: iterator reached end in rank, will exit\n");
      exit(1);
    }
    fprintf(fp, "taxa: %d rank %s\n", taxa, it2->second);
}

void print_chain(kstring_t *kstr, int taxa, int2int &parent, int2char &rank, int2char &name_map,int donewline) {
  int first = 0;
  char sep = '\t';
  print_chain1(kstr, taxa, rank, name_map,sep);
  while (1) {
    print_chain1(kstr, taxa, rank, name_map,sep);
    int2int::iterator it = parent.find(taxa);
    if (it == parent.end()) {
      fprintf(stderr, "\t-> Error: iterator reached end in parent, will exit\n");
      exit(1);
    }
    if (taxa == it->second)  //<- catch root
      break;
    taxa = it->second;

    if(sep=='\t'){
      if(++first > 0)
	sep = ';';
    }
  }
  if(donewline)
    ksprintf(kstr,"\n");
}

int isuniq(std::vector<int> &vec) {
    int ret = 1;
    for (size_t i = 1; i < vec.size(); i++)
        if (vec[0] != vec[i])
            return 0;
    return ret;
}

int get_species1(int taxa, int2int &parent, int2char &rank) {
    //  fprintf(stderr,"\t-> taxa:%d\n",taxa);
    int2char::iterator it;
    while (1) {
        it = rank.find(taxa);
        if (it == rank.end())
            return -1;
        char *val = it->second;
        if (val == NULL) {
	  fprintf(stderr, "\t-> Error: rank value is NULL for taxa:%d, will exit\n", taxa);
	  exit(1);
        }
        if (!strcmp(val, "species"))
            return taxa;
        int2int::iterator pit = parent.find(taxa);
        if (pit == parent.end())
            return -1;
        int next = pit->second;
        if (next == taxa)
            break;
        taxa = next;
    }
    return taxa;
}

#if 0
int2int get_species(int2int &ref2tax, int2int &parent, int2char &rank, int2char &names, FILE *fp) {
    int2int ret;
    for (int2int::iterator it = ref2tax.begin(); it != ref2tax.end(); it++) {
        // fprintf(stderr,"%d\t%d\n",it->first,it->second);
        int asdf = get_species1(it->second, parent, rank);
        if (asdf == -1) {
            fprintf(fp, "\t-> Removing pair(%d,%d) accnumber:%s since doesnt exists in node list\n", it->first, it->second, names[it->second]);
            ref2tax.erase(it);
        } else
            ret[it->second] = asdf;  //
    }
    return ret;
}
#endif
//
char *make_seq(bam1_t *aln) {
    int len = aln->core.l_qseq;
    char *qseq = new char[len + 1];
    uint8_t *q = bam_get_seq(aln);
    for (int i = 0; i < len; i++)
        qseq[i] = seq_nt16_str[bam_seqi(q, i)];
    qseq[len] = '\0';
    //  fprintf(stderr,"seq:%s\n",qseq);
    // exit(0);
    return qseq;
}

// a,c,g,t,n
// A,C,G,T,N
// 0,1,2,3,4
int refToInt[256] = {
    0, 1, 2, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  // 15
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  // 31
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  // 47
    0, 1, 2, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  // 63
    4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4,  // 79
    4, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  // 95
    4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4,  // 111
    4, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  // 127
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  // 143
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  // 159
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  // 175
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  // 191
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  // 207
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  // 223
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  // 239
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4   // 255
};

float gccontent(char *seq) {
    int counts[5] = {0, 0, 0, 0, 0};
    for (size_t i = 0; i < strlen(seq); i++)
      counts[refToInt[(unsigned char)seq[i]]]++;

    float gcs = counts[1] + counts[2];
    float tot = counts[0] + counts[1] + counts[2] + counts[3];
    if (tot == 0)
        return 0.0f;
    return gcs / tot;
}

float gccontent(bam1_t *aln) {
    int counts[5] = {0, 0, 0, 0, 0};

    int len = aln->core.l_qseq;
    uint8_t *q = bam_get_seq(aln);
    for (int i = 0; i < len; i++)
      counts[refToInt[(unsigned char)seq_nt16_str[bam_seqi(q, i)]]]++;

    float gcs = counts[1] + counts[2];
    float tot = counts[0] + counts[1] + counts[2] + counts[3];
    if (tot == 0)
        return 0.0f;
    return gcs / tot;
}

int printonce = 1;
//this function is kept but is not used
void purge(std::vector<int> &taxids, std::vector<int> &specs, std::vector<int> &editdist, std::vector<char> &keep) {
  keep.assign(taxids.size(), 1);
  if (editdist.empty())
    return;

  if (printonce == 1)
    fprintf(stderr, "\t-> purging taxids oldsize:%lu\n", taxids.size());
  if (taxids.size() != specs.size()) {
    fprintf(stderr, "\t-> Error: taxids and specs sizes do not match, will exit\n");
    exit(1);
  }
  if (taxids.size() != editdist.size()) {
    fprintf(stderr, "\t-> Error: taxids and editdist sizes do not match, will exit\n");
    exit(1);
  }

  std::vector<int> taxids_kept;
  std::vector<int> specs_kept;
  taxids_kept.reserve(taxids.size());
  specs_kept.reserve(specs.size());

  const int mylow = *std::min_element(editdist.begin(), editdist.end());
  for (size_t i = 0; i < taxids.size(); i++) {
    if (editdist[i] <= mylow) {
      taxids_kept.push_back(taxids[i]);
      specs_kept.push_back(specs[i]);
      keep[i] = 1;
    } else {
      keep[i] = 0;
    }
  }

  if (printonce-- == 1)
    fprintf(stderr, "\t-> purging taxids newsize:%lu this info is only printed once\n", taxids_kept.size());
  taxids.swap(taxids_kept);
  specs.swap(specs_kept);
  if(specs.empty()){
    fprintf(stderr,"\t-> After purging there is nothing left, will exit\n");
    exit(1);
  }
}

static size_t count_unique_species(const std::vector<int> &specs, const std::vector<char> &keep, bool apply_purge) {
    std::vector<int> species_kept;
    species_kept.reserve(specs.size());
    for (size_t i = 0; i < specs.size(); i++) {
        if (apply_purge && !keep[i])
            continue;
        species_kept.push_back(specs[i]);
    }
    if (species_kept.empty())
        return 0;
    std::sort(species_kept.begin(), species_kept.end());
    species_kept.erase(std::unique(species_kept.begin(), species_kept.end()), species_kept.end());
    return species_kept.size();
}

static void purge_best_as(queue *myq, std::vector<int> &taxids, std::vector<int> &specs, const char *readname) {
    if (taxids.size() != myq->l || specs.size() != myq->l) {
        fprintf(stderr, "\t-> Error: taxids/specs/myq sizes do not match in AS purging, will exit\n");
        exit(1);
    }

    bool have_best = false;
    int best_as = 0;
    for (size_t i = 0; i < myq->l; i++) {
        uint8_t *as_tag = bam_aux_get(myq->ary[i], "AS");
        if (as_tag == NULL) {
            fprintf(stderr, "\t-> Error: --best_as 1 but missing AS tag for read: %s, will exit\n", readname ? readname : "<unknown>");
            exit(1);
        }
        const int as_val = (int)bam_aux2i(as_tag);
        if (!have_best || as_val > best_as) {
            best_as = as_val;
            have_best = true;
        }
    }

    size_t write_idx = 0;
    for (size_t i = 0; i < myq->l; i++) {
        uint8_t *as_tag = bam_aux_get(myq->ary[i], "AS");
        const int as_val = (int)bam_aux2i(as_tag);
        if (as_val != best_as)
            continue;
        if (write_idx != i) {
            std::swap(myq->ary[write_idx], myq->ary[i]);
            taxids[write_idx] = taxids[i];
            specs[write_idx] = specs[i];
        }
        write_idx++;
    }
    myq->l = write_idx;
    taxids.resize(write_idx);
    specs.resize(write_idx);
}

void hts(gzFile fp, samFile *fp_in, int2int &ref2tax, int2int &parent, bam_hdr_t *hdr, int2char &rank, int2char &name_map, int minmapq, int discard, int editMin, int editMax, double scoreLow, double scoreHigh, int maxdust, int minlength, int lca_rank, int family_level, char *prefix, int howmany, samFile *fp_usedreads, int skipnorank, int2int &rank2level, int nthreads, int weighttype,long maxreads,samFile *fp_famout,int rlens_flat_out,int best_as) {
  fprintf(stderr, "[%s] \t-> editMin:%d editmMax:%d scoreLow:%f scoreHigh:%f maxdust:%d minlength:%d discard: %d prefix: %s howmany: %d skipnorank: %d weighttype: %d maxreads: %ld rlens_flat_out: %d best_as: %d\n", __FUNCTION__, editMin, editMax, scoreLow, scoreHigh, maxdust, minlength, discard, prefix, howmany, skipnorank, weighttype,maxreads,rlens_flat_out,best_as);
  if (fp_in == NULL) {
    fprintf(stderr, "\t-> Error: fp_in is NULL (failed to open input file), will exit\n");
    exit(1);
  }
    damage *dmg = new damage(howmany, nthreads, 13);
    bam1_t *aln = bam_init1();  // initialize an alignment

    char *last = NULL;
    char *seq = NULL;
    std::vector<int> taxids;
    std::vector<int> specs;
    std::vector<int> editdist;
    std::vector<char> keep;
    queue *myq = init_queue(500);

    int lca;
    int2int closest_species;
    kstring_t *kstr = new kstring_t;
    kstr->s = NULL;kstr->l = kstr->m =0;
    long nreads = 0;
    while (sam_read1(fp_in, hdr, aln) >= 0) {
      if(aln->core.l_qseq==0){
	fprintf(stderr,"\t-> sequence in read has zero length, assumes corrupt sam/bam/cram will exit\n");
	exit(1);
      }
      if(maxreads!=-1&&nreads>=maxreads)
	break;
      if (bam_is_unmapped(aln)) {
	// fprintf(stderr,"skipping: %s unmapped \n",bam_get_qname(b));
	continue;
      }
        if (bam_is_failed(aln)) {
            // fprintf(stderr,"skipping: %s failed: flags=%d \n",bam_get_qname(b),b->core.flag);
            continue;
        }
        char *qname = bam_get_qname(aln);
        int chr = aln->core.tid;  // contig name (chromosome)
        //    fprintf(stderr,"%d %d\n",aln->core.qual,minmapq);
        static int ntimes = 3;
        if (aln->core.qual < minmapq) {
            if (ntimes > 0) {
                ntimes--;
                fprintf(stderr, "Discarding due to low mapq, this message will only be printed three times\n");
            }
            continue;
        }

        if (discard > 0 && (aln->core.flag & discard)) {
            fprintf(stderr, "Discard: %d coreflag:%d OR %d\n", discard, aln->core.flag, aln->core.flag & discard);
            fprintf(stderr, "Discarding due to core flag\n");
            continue;
        }
        if (last == NULL) {
            last = strdup(qname);
            seq = make_seq(aln);
        }
        if (minlength != -1 && (aln->core.l_qseq < minlength))
            continue;
        if (maxdust != -1) {
            const int32_t dusts = (int32_t)(0.5 + dust_score_nt16(bam_get_seq(aln), aln->core.l_qseq, 64));
            if (dusts > maxdust)
                continue;
        }
        // change of ref
        if (strcmp(last, qname) != 0) {
            if (taxids.size() > 0) {
                if (best_as)
                    purge_best_as(myq, taxids, specs, last);
                //	fprintf(stderr,"length of taxids:%lu and other:%lu minedit:%d\n",taxids.size(),editdist.size(),*std::min_element(editdist.begin(),editdist.end()));

                size_t size = taxids.size();
		if (size != myq->l) {
		  fprintf(stderr, "\t-> Error: size does not match myq->l, will exit\n");
		  exit(1);
		}
                // Legacy read-group purging is disabled: edit distance filtering is per-alignment only.
                const bool apply_purge = false;
                if (apply_purge)
                    purge(taxids, specs, editdist, keep);
		nreads++;
                lca = do_lca(taxids, parent);
                //	fprintf(stderr,"myq->l: %d\n",myq->l);
                if (lca != -1) {
                    const size_t nused = apply_purge ? taxids.size() : size;
                    const size_t nspecies = count_unique_species(specs, keep, apply_purge);
                    int32_t dustscore = 0;
                    if (myq->l > 0)
                        dustscore = (int32_t)(0.5 + dust_score_nt16(bam_get_seq(myq->ary[0]), myq->ary[0]->core.l_qseq, 64));
                    gzprintf(fp, "%s\t%s\t%lu\t%lu\t%lu\t%d\t%f", last, seq, strlen(seq), nused, nspecies, dustscore, gccontent(seq));
		   
		    print_chain(kstr, lca, parent, rank, name_map,1);
		    gzwrite(fp,kstr->s,kstr->l);
		    kstr->l =0;

                    if ( isuniq(specs)) {
                        int2int::iterator it = specWeight.find(specs[0]);
                        if (it == specWeight.end())
                            specWeight[specs[0]] = 1;
                        else
                            it->second = it->second + 1;
                    }

                    // lca_rank is integer and is different from minus one
                    int2int::iterator myit = rank2level.find(lca);
		    if (myit == rank2level.end()) {
		      fprintf(stderr, "\t-> Error: iterator reached end in rank2level, will exit\n");
		      exit(1);
		    }
		    //write to family out
                    if (myit->second != -1 && (myit->second <= family_level)) {
		       for (size_t i = 0; i < myq->l; i++) {
			 if (apply_purge && !keep[i])
			   continue;
			 if(fp_famout){
			   if (sam_write1(fp_famout, hdr, myq->ary[i]) < 0) {
			     fprintf(stderr, "\t-> Error: failed to write record with sam_write1, will exit\n");
			     exit(1);
			   }
			 }
		       }
		    }
		    //standard analyses
		    if (myit->second != -1 && (myit->second <= lca_rank)) {
                        adder(lca, strlen(seq), gccontent(seq), (float)dustscore, (float)nspecies);
			const float dmgw = (weighttype == 0) ? 1.0f : (1.0f / (float)(apply_purge ? nused : myq->l));
			            //fprintf(stderr,"Looping through alignments we have :%d \n",myq->l);
                        for (size_t i = 0; i < myq->l; i++) {
			  if (apply_purge && !keep[i])
			    continue;
			  
			  int2int::iterator it2k = ref2tax.find(myq->ary[i]->core.tid);
			  if (it2k == ref2tax.end()) {
			    fprintf(stderr, "\t-> Error: iterator reached end in ref2tax, will exit\n");
			    exit(1);
			  }
			  int2char::iterator ititit = rank.find(it2k->second);
			  if (ititit == rank.end()) {
			    fprintf(stderr, "\t-> Potential problem no rank for taxid: %d\n", it2k->second);
			    continue;
			  }
			  if (skipnorank == 1 && strcasecmp(ititit->second, "no rank") == 0)
			    continue;
			  dmg->damage_analysis(myq->ary[i], it2k->second, dmgw);
			  if (fp_usedreads){
			    if (sam_write1(fp_usedreads, hdr, myq->ary[i]) < 0) {
			      fprintf(stderr, "\t-> Error: failed to write record with sam_write1 (fp_usedreads), will exit\n");
			      exit(1);
			    }
			  }
                        }
                    }
                }
            }
            specs.clear();
            editdist.clear();
            keep.clear();
            myq->l = 0;
            free(last);
            delete[] seq;
            last = strdup(qname);
            seq = make_seq(aln);
        }//of readgroup analyses

        // filter by nm
        uint8_t *nm = bam_aux_get(aln, "NM");
        int thiseditdist = -1;;
        if (nm != NULL) {
            thiseditdist = (int)bam_aux2i(nm);
            //      fprintf(stderr,"[%d] nm:%d\t",inc++,val);
            if (editMin != -1 && thiseditdist < editMin) {
                // Drop only this alignment; keep the rest of the read group.
                continue;
            } else if (editMax != -1 && thiseditdist > editMax) {
                // fprintf(stderr,"continued1\n");
                continue;
            }
            double seqlen = aln->core.l_qseq;
            double myscore = 1.0 - (((double)thiseditdist) / seqlen);
            //      fprintf(stderr," score:%f\t",myscore);
            if (myscore > scoreHigh) {
                // Drop only this alignment; keep the rest of the read group.
                continue;
            } else if (myscore < scoreLow) {
                //	fprintf(stderr,"continued2\n");
                continue;
            }
        }
	
        // See if cloests speciest exists and plug into closests species
        int dingdong = -1;//dingdong is obviously the taxid of the closests species
        int2int::iterator it = ref2tax.find(chr);
        if (it != ref2tax.end()) {
            int2int::iterator it2 = closest_species.find(it->second);
            if (it2 != closest_species.end())
                dingdong = it2->second;
            else {
                dingdong = get_species1(it->second, parent, rank);
                if (dingdong != -1)
                    closest_species[it->second] = dingdong;
            }
            // fprintf(stderr,"\t-> closests size:%lu\n",closest_species.size());
        }

        if (it == ref2tax.end() || dingdong == -1) {
	  int2int::iterator it2missing = i2i_missing.find(chr);
            if (it2missing == i2i_missing.end()) {
                fprintf(stderr, "[log] \t-> problem finding id:%d chrname:%s (due to problem with missing entries in nodes.dmp or supporting files)\n", chr, hdr->target_name[chr]);
                i2i_missing[chr] = 1;
            } else
                it2missing->second = it2missing->second + 1;
        } else {
	  if (bam_copy1(myq->ary[myq->l], aln) == NULL) {
	    fprintf(stderr, "\t-> Error: bam_copy1 returned NULL, will exit\n");
	    exit(1);
	  }
            myq->l++;
            if (myq->l == myq->m)
                expand_queue(myq);
            taxids.push_back(it->second);
            specs.push_back(dingdong);
	    if(thiseditdist!=-1)
	      editdist.push_back(thiseditdist);
        }
    }
    if (taxids.size() > 0) {
        if (best_as)
            purge_best_as(myq, taxids, specs, last);
        size_t size = taxids.size();
	if (size != myq->l) {
	  fprintf(stderr, "\t-> Error: size does not match myq->l, will exit\n");
	  exit(1);
	}
        // Legacy read-group purging is disabled: edit distance filtering is per-alignment only.
        const bool apply_purge = false;
        if (apply_purge)
            purge(taxids, specs, editdist, keep);

        //  fprintf(stderr,"ntaxids: %lu\n",taxids.size());
	nreads++;
        lca = do_lca(taxids, parent);
        //    fprintf(stderr,"myq->l: %d lca: %d \n",myq->l,lca);
        if (lca != -1) {
            const size_t nused = apply_purge ? taxids.size() : size;
            const size_t nspecies = count_unique_species(specs, keep, apply_purge);
            int32_t dustscore = 0;
            if (myq->l > 0)
                dustscore = (int32_t)(0.5 + dust_score_nt16(bam_get_seq(myq->ary[0]), myq->ary[0]->core.l_qseq, 64));
            gzprintf(fp, "%s\t%s\t%lu\t%lu\t%lu\t%d\t%f", last, seq, strlen(seq), nused, nspecies, dustscore, gccontent(seq));
            print_chain(kstr, lca, parent, rank, name_map,1);
	    gzwrite(fp,kstr->s,kstr->l);
	    kstr->l = 0;
            if (isuniq(specs)) {
                int2int::iterator it = specWeight.find(specs[0]);
                if (it == specWeight.end())
                    specWeight[specs[0]] = 1;
                else
                    it->second = it->second + 1;
            }
            // lca_rank is integer and is different from minus one
            int2int::iterator myit = rank2level.find(lca);
	    if (myit == rank2level.end()) {
	      fprintf(stderr, "\t-> Error: iterator reached end in rank2level, will exit\n");
	      exit(1);
	    }
	    //write to family out
            if (myit->second != -1 && (myit->second <= family_level)) {
	      for (size_t i = 0; i < myq->l; i++) {
		if (apply_purge && !keep[i])
		  continue;
		if(fp_famout){
		  if (sam_write1(fp_famout, hdr, myq->ary[i]) < 0) {
		    fprintf(stderr, "\t-> Error: failed to write record with sam_write1 (fp_famout), will exit\n");
		    exit(1);
		  }
		}
	      }
	    }
            if (myit->second != -1 && (myit->second <= lca_rank)) {
                adder(lca, strlen(seq), gccontent(seq), (float)dustscore, (float)nspecies);
		const float dmgw = (weighttype == 0) ? 1.0f : (1.0f / (float)(apply_purge ? nused : myq->l));
                //      if(correct_rank(lca_rank,lca,rank,norank2species)){
		        //fprintf(stderr,"Looping through alignments we have :%d \n",myq->l);
                for (size_t i = 0; i < myq->l; i++) {
		    if (apply_purge && !keep[i])
		        continue;
                    // dmg->damage_analysis(myq->ary[i],myq->ary[i]->core.tid);
                    int2int::iterator ittt = ref2tax.find(myq->ary[i]->core.tid);
		    if (ittt == ref2tax.end()) {
		      fprintf(stderr, "\t-> Error: iterator reached end in ref2tax (ittt), will exit\n");
		      exit(1);
		    }
                    int2char::iterator ititit = rank.find(ittt->second);
                    if (ititit == rank.end()) {
                        fprintf(stderr, "\t-> Potential problem no rank for taxid: %d\n", ittt->first);
                        continue;
                    }
                    //	  fprintf(stderr,"uaua: %s taxid: %d\n",ititit->second,ititit->first);
                    if (skipnorank == 1 && strcasecmp(ititit->second, "no rank") == 0)
                        continue;
                    //	  fprintf(stderr,"uaua\n");
                    dmg->damage_analysis(myq->ary[i], ittt->second, dmgw);
                    if (fp_usedreads){
		      if (sam_write1(fp_usedreads, hdr, myq->ary[i]) < 0) {
			fprintf(stderr, "\t-> Error: failed to write record with sam_write1 (fp_usedreads), will exit\n");
			exit(1);
		      }
		    }
                }
            }
        }
    }
    fprintf(stderr,"maxreads: %ld nreads: %ld\n",maxreads,nreads);
    dmg->bwrite(prefix,rlens_flat_out);

    specs.clear();
    editdist.clear();
    keep.clear();
    bam_destroy1(aln);
    sam_close(fp_in);

    if (seq)
        delete[] seq;
    if (last)
        free(last);
    destroy_damage(dmg);
    destroy_queue(myq);
    free(kstr->s);delete kstr;
    return;  // 0;
}

void print_ref_rank_species(bam_hdr_t *h, int2int &ref2tax, int2char &names, int2char &rank) {
    for (int i = 0; i < h->n_targets; i++) {
        fprintf(stdout, "%d\t%s\t%s\n", i, names[ref2tax[i]], rank[ref2tax[i]]);
    }
}

int calc_valens(int2int &ref2tax, int2int &parent) {
    int2int ret;
    for (int2int::iterator it = ref2tax.begin(); it != ref2tax.end(); it++) {
        int2int::iterator pit = parent.find(it->second);
        if (pit == parent.end() || pit->second == 1)
            continue;
        //    fprintf(stdout,"%d %d\n",pit->first,pit->second);
        int2int::iterator rit = ret.find(pit->second);
        if (rit == ret.end())
            ret[pit->second] = 1;
        else
            rit->second = rit->second + 1;
    }

    for (int2int::iterator it = ret.begin(); it != ret.end(); it++)
        fprintf(stdout, "%d\t%d\n", it->first, it->second);
    return 0;
}

int calc_dist2root(int2int &ref2tax, int2int &parent) {
    int2int ret;
    for (int2int::iterator it = ref2tax.begin(); it != ref2tax.end(); it++) {
        int2int::iterator pit = parent.find(it->second);
        if (pit == parent.end() || pit->second == 1)
            continue;
        //    fprintf(stdout,"%d %d\n",pit->first,pit->second);
        int2int::iterator rit = ret.find(pit->second);
        if (rit == ret.end())
            ret[pit->second] = 1;
        else
            rit->second = rit->second + 1;
    }

    for (int2int::iterator it = ret.begin(); it != ret.end(); it++)
        fprintf(stdout, "%d\t%d\n", it->first, it->second);
    return 0;
}
#if 0
int2node makeNodes(int2int &parent){
  int2node ret;
  for(int2int::iterator it=parent.begin();it!=parent.end();it++){
    int2node::iterator it2=ret.find(it->second);
    if(it2==ret.end()){
      node nd;
      nd.up=it->second;
      ret[it->first] = nd;
    }
    
  }
  return ret;
}
#endif

int main_lca(int argc, char **argv) {
    htsFormat *dingding2 = (htsFormat *)calloc(1, sizeof(htsFormat));
    if (argc == 1 || (argc == 2 && (!strcmp(argv[1], "--help") || !strcmp(argv[1], "-h")))) {
        fprintf(stderr, "\nUsage: ./metaDMG-cpp lca [options]\n");
        fprintf(stderr, "Core options:\n");
        fprintf(stderr, "  --bam FILE\n");
        fprintf(stderr, "  --names FILE\n");
        fprintf(stderr, "  --nodes FILE\n");
        fprintf(stderr, "  --acc2tax FILE\n");
        fprintf(stderr, "  --merged FILE           NCBI merged.dmp TaxID redirects\n");
        fprintf(stderr, "  --delnodes FILE         NCBI delnodes.dmp deleted TaxIDs\n");
        fprintf(stderr, "  --fix_ncbi <0|1>        Deprecated legacy hard-coded corrections (default: 1; alias --fix-ncbi)\n");
        fprintf(stderr, "Taxonomy options:\n");
        fprintf(stderr, "  --lca_rank STR           (default: species) family/genus/species: rank used for the summary statistics\n");
        fprintf(stderr, "  --no_rank2species <0|1>  (default: 0) 1: treat \"no rank\" nodes as species level\n");
        fprintf(stderr, "  --skip_no_rank <0|1>     (default: 1) 1: leave out alignments to \"no rank\" taxids from the damage counts\n");
        fprintf(stderr, "Filtering options:\n");
        fprintf(stderr, "  --edit_dist_min INT      (default: -1 disabled)\n");
        fprintf(stderr, "  --edit_dist_max INT      (default: -1 disabled)\n");
        fprintf(stderr, "  --sim_score_low FLOAT    (default: 0)\n");
        fprintf(stderr, "  --sim_score_high FLOAT   (default: 1)\n");
        fprintf(stderr, "  --minAni/--min_ani FLOAT alias for --sim_score_low\n");
        fprintf(stderr, "  --maxAni/--max_ani FLOAT alias for --sim_score_high\n");
        fprintf(stderr, "  --maxdust INT            (0-100, default: -1 disabled)\n");
        fprintf(stderr, "  --best_as <0|1>          (default: 0, keep only best AS per read; ties kept)\n");
        fprintf(stderr, "  --min_mapq INT           (default: 0)\n");
        fprintf(stderr, "  --min_length INT         (default: -1 disabled)\n");
        fprintf(stderr, "  --discard INT            (default: 516) skip reads whose SAM flag shares a bit with INT, like samtools view -F\n");
        fprintf(stderr, "  --maxreads INT           (default: -1 no limit) stop after this many read groups\n");
        fprintf(stderr, "Output/options:\n");
        fprintf(stderr, "  --out_prefix STR         (default: outnames; alias --out)\n");
        fprintf(stderr, "  --threads INT            (default: 4; alias -n)\n");
        fprintf(stderr, "  --used_reads <0|1>       (default: 1) write <out_prefix>.usedreads.bam with the reads used\n");
        fprintf(stderr, "  --famout <0|1>           (default: 1) write <out_prefix>.famoutreads.bam with reads whose LCA is family or lower\n");
        fprintf(stderr, "  --rlens_flat_out <0|1>   (default: 0; alias -rfo) write read lengths as one id/rlen/count per line\n");
        fprintf(stderr, "  --filtered_acc2tax FILE  write the acc2tax lines for the references in the BAM to FILE\n");
        fprintf(stderr, "  --useDump <0|1>          (default: 0) cache the acc2tax lookup as a .bin file in the --temp folder\n");
        fprintf(stderr, "  --temp STR               (default: \"\") prefix/folder for the --useDump cache\n");
        fprintf(stderr, "  --ignore_errors <0|1>    (default: 0; alias -i) 1: continue on errors instead of stopping\n");
        fprintf(stderr, "Damage options:\n");
        fprintf(stderr, "  --how_many INT           (default: 5) number of positions from each read end in the damage matrix\n");
        fprintf(stderr, "  --weight_type <0|1>      (default: 1) weight of each alignment in the damage counts\n");
        fprintf(stderr, "                           0: every alignment counts 1 (a read with k alignments counts k)\n");
        fprintf(stderr, "                           1: every alignment counts 1/k (each read counts 1 in total)\n");
        fprintf(stderr, "Version: %s\n\n", METADAMAGE_VERSION);
        return 0;
    }
    catchkill();
#if 0
  int2int ww = get_weight(argv[1]);
  return 0;
#endif
    time_t t2 = time(NULL);

    pars *p = get_pars(--argc, ++argv);
    print_pars(stderr, p);
    if (p->maxdust < -1 || p->maxdust > 100) {
        fprintf(stderr, "\t-> Error: --maxdust must be -1 (disabled) or between 0 and 100\n");
        exit(1);
    }
    if (p->best_as != 0 && p->best_as != 1) {
        fprintf(stderr, "\t-> Error: --best_as must be 0 or 1\n");
        exit(1);
    }
    gzprintf(p->fp1,"#./metaDMG-cpp lca ");
    for(int i=0;i<argc;i++)
      gzprintf(p->fp1,"%s ",argv[i]);
    gzprintf(p->fp1,"\n");
    // map of bamref ->taxid
    int2int *ref2tax = NULL;
    //  fprintf(stderr,"p->header: %p\n",p->header);
    if (p->header)
      ref2tax = bamRefId2tax(p->header, p->acc2taxfile, p->htsfile, errmap, p->tempfolder, p->useDump, p->filteredAcc2taxfile,NULL);
    if(ref2tax==NULL){
      fprintf(stderr,"\t-> It is a requirement that the input bam/sam/cram contains a header\n");
      exit(1);
    }
    // map of taxid -> taxid
    int2int parent;
    // map of taxid -> rank
    int2char rank;
    // map of taxid -> name
    // map of parent -> child taxids
    int2intvec child;

    int2char name_map = parse_names(p->namesfile);

    parse_nodes(p->nodesfile, rank, parent, child, 0);
    normalize_ncbi_taxids(*ref2tax, p->mergedfile, p->delnodesfile, parent);
    int lca_rank;
    int family_level;
    // converts each taxid to a intrepresentation of the rank, we call this level
    int2int tax2level = rank2level(rank, p->norank2species, p->lca_rank, lca_rank, family_level);
    //  calc_valens(ref2tax,parent);
    if (0) {
        print_ref_rank_species(p->header, *ref2tax, name_map, rank);
        return 0;
    }

    // closes species (direction of root) for a taxid
    //   int2int closest_species=get_species(ref2tax,parent,rank,name_map,p->fp3);
    //   fprintf(stderr,"\t-> Number of items in closest_species map:%lu\n",closest_species.size());

    if (p->fixdb) {
        fprintf(stderr, "\t-> Warning: applying deprecated hard-coded --fix_ncbi corrections\n");
        mod_db(mod_in, mod_out, parent, rank, name_map,ref2tax);
    }
    samFile *usedreads_sam = NULL;
    if (p->usedreads_sam != NULL) {  // p->usedreads sam is const *, sorry this is confusing
        char out_mode[5] = "wb";
        if ((usedreads_sam = sam_open_format(p->usedreads_sam, out_mode, dingding2)) == 0) {
            fprintf(stderr, "Error opening file for writing\n");
            exit(0);
        }
        if (sam_hdr_write(usedreads_sam, p->header) < 0)
            fprintf(stderr, "writing headers to %s", p->usedreads_sam);
    }
    samFile *famout_sam = NULL;
    if (p->famout_sam != NULL) {  // p->usedreads sam is const *, sorry this is confusing
      char out_mode[5] = "wb";
      if ((famout_sam = sam_open_format(p->famout_sam, out_mode, dingding2)) == 0) {
	fprintf(stderr, "Error opening file for writing\n");
	exit(0);
      }
      if (sam_hdr_write(famout_sam, p->header) < 0)
	fprintf(stderr, "writing headers to %s", p->famout_sam);
    }
    gzprintf(p->fp1,"queryid\tseq\tlen\tnaln\tnspec\tdustscore\tgc\tlca\ttaxa_path\n");
    hts(p->fp1, p->hts, *ref2tax, parent, p->header, rank, name_map, p->minmapq, p->discard, p->editdistMin, p->editdistMax, p->simscoreLow, p->simscoreHigh, p->maxdust, p->minlength, lca_rank, family_level, p->outnames, p->howmany, usedreads_sam, p->skipnorank, tax2level, p->nthreads, p->weighttype,p->maxreads,famout_sam,p->rlens_flat_out,p->best_as);

    fprintf(stderr, "\t-> Number of species with reads that map uniquely: %lu\n", specWeight.size());

    for (int2int::iterator it = errmap.begin(); it != errmap.end(); it++)
        fprintf(stderr, "[log] err\t%d\t%d\n", it->first, it->second);
#if 0
  for(int2int::iterator it=i2i_missing.begin();it!=i2i_missing.end();it++)
    fprintf(p->fp3,"missingtaxid \t%d\t%d\t%s\n",it->first,it->second,p->header[it->first]);
#endif
    // p->header points to bam_hdr_t what is expected here?
    for (int2int::iterator it = specWeight.begin(); 0 && it != specWeight.end(); it++)
      gzprintf(p->fp2, "%d\t%s\t%d\n", it->first, name_map[it->first], it->second);

    fprintf(stderr, "\t-> [ALL done] walltime used =  %.2f sec\n", (float)(time(NULL) - t2));

    if (usedreads_sam != NULL)
        sam_close(usedreads_sam);
    if (famout_sam != NULL)
      sam_close(famout_sam);
    if (p->fp_lcadist) {
        gzprintf(p->fp_lcadist,"taxid\tnreads\tmean_len\tvar_len\tmean_gc\tvar_gc\tmean_dust\tvar_dust\tmean_nspec\tvar_nspec\tlca\trank\n");
        for (std::map<int, lcatriplet>::iterator it = lcastat.begin(); it != lcastat.end(); it++) {
            lcatriplet tmp = it->second;
            gzprintf(p->fp_lcadist, "%d\t%zu\t%f\t%f\t%f\t%f\t%f\t%f\t%f\t%f",
                     it->first, tmp.nreads,
                     mean(tmp.readlengths), var(tmp.readlengths),
                     mean(tmp.gccontents), var(tmp.gccontents),
                     mean(tmp.dustscores), var(tmp.dustscores),
                     mean(tmp.nspecies), var(tmp.nspecies));
            int2char::iterator it1 = name_map.find(it->first);
            int2char::iterator it2 = rank.find(it->first);
            char *namnam, *rankrank;
            namnam = rankrank = NULL;
            if (it1 != name_map.end())
                namnam = it1->second;
            if (it2 != rank.end())
                rankrank = it2->second;
            gzprintf(p->fp_lcadist, "\t\"%s\"\t\"%s\"\n",
                     namnam ? namnam : "<missing-name>",
                     rankrank ? rankrank : "<missing-rank>");
        }
    }

    for (int2char::iterator it = name_map.begin(); it != name_map.end(); it++)
        free(it->second);
    for (int2char::iterator it = rank.begin(); it != rank.end(); it++)
        free(it->second);
    if (ref2tax)
        delete ref2tax;
    free(dingding2);
    pars_free(p);
    return 0;
}

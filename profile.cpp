#include "profile.h"

#include <ctype.h>           // for toupper, isalpha, isdigit
#include <htslib/bgzf.h>     // for bgzf_read, bgzf_write, bgzf_close, bgzf...
#include <htslib/hts.h>      // for kstring_t, BGZF, kroundup32
#include <htslib/kstring.h>  // for ksprintf, kputc
#include <htslib/sam.h>      // for bam1_t, bam1_core_t, bam_aux_get, bam_g...
#include <stdint.h>          // for int32_t, uint32_t, uint8_t

#include <algorithm>  // for max
#include <cmath>      // for log10
#include <cstring>    // for strlen, strtok, memset, strdup
#include <vector>     // for vector


void my_bgzf_write(BGZF *what, const void *the, size_t fuck ){
  if(bgzf_write(what,the,fuck)!=(ssize_t) fuck){
    fprintf(stderr,"\t-> Problem writing to file\n");
    exit(1);
  }
}

void my_bgzf_read(BGZF *what, void *the, size_t fuck ){
  if(bgzf_read(what,the,fuck)!=(ssize_t) fuck){
    fprintf(stderr,"\t-> Problem writing to file\n");
    exit(1);
  }
}

const char BDAMAGE_MAGIC[8] = {'b', 'd', 'a', 'm', '1', '\0', '\0', '\0'};

int bdamage_read_header(BGZF *fp, int *version, int *maxlength) {
    char first[4];
    if (bgzf_read(fp, first, 4) != 4) {
        fprintf(stderr, "\t-> Error: could not read the bdamage header\n");
        return -1;
    }
    if (memcmp(first, BDAMAGE_MAGIC, 4) == 0) {
        char rest[4];
        if (bgzf_read(fp, rest, 4) != 4) {
            fprintf(stderr, "\t-> Error: could not read the bdamage header\n");
            return -1;
        }
        if (memcmp(rest, BDAMAGE_MAGIC + 4, 4) != 0) {
            fprintf(stderr, "\t-> Error: unsupported bdamage version '%.4s%.4s'; this metaDMG-cpp reads version 0 and 1\n", first, rest);
            return -1;
        }
        int32_t ml;
        if (bgzf_read(fp, &ml, sizeof(int32_t)) != sizeof(int32_t)) {
            fprintf(stderr, "\t-> Error: could not read the bdamage header\n");
            return -1;
        }
        *version = 1;
        *maxlength = ml;
    } else {
        // version 0 has no magic: the first 4 bytes are MAXLENGTH
        int32_t ml;
        memcpy(&ml, first, sizeof(int32_t));
        *version = 0;
        *maxlength = ml;
    }
    if (*maxlength <= 0) {
        fprintf(stderr, "\t-> Error: invalid number of positions in bdamage header: %d\n", *maxlength);
        return -1;
    }
    return 0;
}

int bdamage_read_record_header(BGZF *fp, int version, int *id, size_t *nalign) {
    int32_t rid;
    ssize_t nread = bgzf_read(fp, &rid, sizeof(int32_t));
    if (nread == 0)
        return 0;
    if (nread != sizeof(int32_t))
        return -1;
    if (version == 0) {
        int32_t n;
        if (bgzf_read(fp, &n, sizeof(int32_t)) != sizeof(int32_t) || n < 0)
            return -1;
        *nalign = (size_t)n;
    } else {
        int64_t n;
        if (bgzf_read(fp, &n, sizeof(int64_t)) != sizeof(int64_t) || n < 0)
            return -1;
        *nalign = (size_t)n;
    }
    *id = rid;
    return 1;
}

int bdamage_write_header(BGZF *fp, int maxlength) {
    int32_t ml = maxlength;
    if (bgzf_write(fp, BDAMAGE_MAGIC, sizeof(BDAMAGE_MAGIC)) != (ssize_t)sizeof(BDAMAGE_MAGIC))
        return -1;
    if (bgzf_write(fp, &ml, sizeof(int32_t)) != sizeof(int32_t))
        return -1;
    return 0;
}

int bdamage_write_record_header(BGZF *fp, int id, size_t nalign) {
    int32_t rid = id;
    int64_t n = (int64_t)nalign;
    if (bgzf_write(fp, &rid, sizeof(int32_t)) != sizeof(int32_t))
        return -1;
    if (bgzf_write(fp, &n, sizeof(int64_t)) != sizeof(int64_t))
        return -1;
    return 0;
}

float **getmatrix(size_t x, size_t y) {
    float **ret = new float *[x];
    for (size_t i = 0; i < x; i++) {
        ret[i] = new float[y];
        for (size_t j = 0; j < y; j++)
            ret[i][j] = 0;
    }
    return ret;
}

void destroymatrix(float **d, size_t x) {
    for (size_t i = 0; i < x; i++)
        delete[] d[i];
    delete[] d;
}

void destroy_damage(damage *dmg) {
    for (std::map<int, triple>::iterator it = dmg->assoc.begin(); it != dmg->assoc.end(); it++) {
        destroymatrix(it->second.mm5pF, dmg->MAXLENGTH);
        destroymatrix(it->second.mm3pF, dmg->MAXLENGTH);
	delete [] it->second.rlens;
    }
    free(dmg->reconstructedReference.first->s);

    delete dmg->reconstructedReference.first;
    delete dmg;
}

BGZF *my_bgzf_open(const char *name, int nthreads) {
    BGZF *ret = NULL;
    ret = bgzf_open(name, "wb");
    if (ret == NULL) {
      fprintf(stderr, "\t-> Error: ret is NULL, will exit\n");
      exit(1);
    }
    if (nthreads > 1) {
        fprintf(stderr, "\t-> Setting threads to: %d \n", nthreads);
        bgzf_mt(ret, nthreads, 64);
    }

    return ret;
}

// A=0,C=1,G=2,T=3
char refToChar[256] = {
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

char toIndex[4][4] = {
    {0, 1, 2, 3},
    {4, 5, 6, 7},
    {8, 9, 10, 11},
    {12, 13, 14, 15}};
// a->t,c->g,g->c,t->a
char com[4] = {3, 2, 1, 0};

typedef struct {
    char bp;
    int offset;
} mdField;

static char DUMMYCHAR = '#';

void mdString2Vector2(const uint8_t *md, std::vector<mdField> &toReturn) {
    const char *mdFieldToParse = (const char *)md + 1;
    toReturn.clear();
    size_t i = 0;
    // int addToOffset=0;
    mdField toadd;

    toadd.offset = 0;
    toadd.bp = 'N';

    while (strlen(mdFieldToParse) != i) {
        if (isdigit(mdFieldToParse[i])) {
            toadd.offset = toadd.offset * 10 + mdFieldToParse[i] - '0';
        } else {
            // deletions in read (insertion in reference)
            if (mdFieldToParse[i] == '^') {
                if (toadd.offset != 0) {
                    toadd.bp = DUMMYCHAR;
                    toReturn.push_back(toadd);
                    toadd.offset = 0;
                    toadd.bp = 'N';
                }

                i++;
                mdField toadd2;
                toadd2.offset = 0;
                toadd2.bp = '^';
                while (isalpha(mdFieldToParse[i])) {
                    i++;
                    toadd2.offset++;
                }
                toReturn.push_back(toadd2);
                i--;
            } else {
                toadd.bp = mdFieldToParse[i];
                toReturn.push_back(toadd);

                toadd.offset = 0;
                toadd.bp = 'N';
            }
        }
        i++;
    }
}

void reconstructRefWithPosHTS(const bam1_t *b, std::pair<kstring_t *, std::vector<int> > &pp, char *reconstructedTemp) {
    pp.first->l = 0;
    pp.second.clear();

    std::vector<mdField> parsedMD;
    // skip unmapped
    if (((b)->core.flag & BAM_FUNMAP) != 0) {
        fprintf(stderr, "The function reconstructRefWithPosOnReadHTS()  cannot be called for unmapped reads\n");
        exit(1);
    }

    uint8_t *mdptr = bam_aux_get(b, "MD");
    //    fprintf(stderr,"%s\n",bam_get_qname(b));
    if (mdptr == NULL) {
        fprintf(stderr, "ReconsReferenceHTSLIB: Cannot get MD tag from:%s ", bam_get_qname(b));
        exit(1);
    }

    int32_t n_cigar_op = b->core.n_cigar;
    uint32_t *cigar = bam_get_cigar(b);

    int at = 0;
    for (int32_t i = 0; i < n_cigar_op; i++) {
        int op = bam_cigar_op(cigar[i]);
        // D, N, H and P do not consume query bases; deletions are handled via '^' in the MD tag
        if (!(bam_cigar_type(op) & 1))
            continue;
        // '=' and 'X' are aligned bases just like 'M'; the MD tag tells us the reference base
        char opchr = (op == BAM_CEQUAL || op == BAM_CDIFF) ? 'M' : bam_cigar_opchr(cigar[i]);
        int32_t oplen = bam_cigar_oplen(cigar[i]);
        if (at + oplen > b->core.l_qseq) {
            fprintf(stderr, "CIGAR query length exceeds sequence length for read: %s\n", bam_get_qname(b));
            exit(1);
        }
        memset(reconstructedTemp + at, opchr, oplen);
        at += oplen;
    }

    // get a vector representation of the MD field
    mdString2Vector2(mdptr, parsedMD);
#if 0
    for(int i=0;i<parsedMD.size();i++)
      fprintf(stderr,"\t-> %d) %c %d\n",i,parsedMD[i].bp,parsedMD[i].offset);
#endif

    // int initialPositionControl=al->Position;
    int initialPositionControl = b->core.pos;

    // combine the CIGAR and MD into one single string
    int mdVectorIndex = 0;
    unsigned int funkydonky = at;
    for (unsigned int i = 0; i < funkydonky; i++) {
        if (reconstructedTemp[i] == 'M') {  // only look at matches and indels

            if (mdVectorIndex < (int)parsedMD.size()) {  // still have mismatches

                if (parsedMD[mdVectorIndex].offset == 0) {  // we have reached a mismatch

                    if (parsedMD[mdVectorIndex].bp == DUMMYCHAR) {  // no char to add, need to backtrack on the CIGAR
                        i--;
                    } else {
                        kputc(parsedMD[mdVectorIndex].bp, pp.first);
                        pp.second.push_back(initialPositionControl++);
                    }
                    mdVectorIndex++;
                } else {  // wait until we reach a mismatch
                    kputc(reconstructedTemp[i], pp.first);
                    parsedMD[mdVectorIndex].offset--;
                    pp.second.push_back(initialPositionControl++);
                }

                while ((mdVectorIndex < (int)parsedMD.size()) && (parsedMD[mdVectorIndex].bp == '^')) {
                    initialPositionControl += parsedMD[mdVectorIndex].offset;
                    mdVectorIndex++;
                }

            } else {
                kputc(reconstructedTemp[i], pp.first);
                pp.second.push_back(initialPositionControl++);
            }
        } else {
            if (reconstructedTemp[i] == 'S' || reconstructedTemp[i] == 'I') {  // soft clipped bases and indels
                kputc(reconstructedTemp[i], pp.first);
                pp.second.push_back(initialPositionControl);
            }
        }
    }

    if (strlen(pp.first->s) !=(size_t) b->core.l_qseq) {
        fprintf(stderr, "Could not recreate the sequence for read: %s pp.first->s: %s strlen():%zu\n", bam_get_qname(b), pp.first->s, strlen(pp.first->s));
        exit(1);
    }

    if (pp.second.size() != strlen(pp.first->s)) {
        fprintf(stderr, "Could not determine the positions for the read: %s\n", bam_get_qname(b));
        exit(1);
    }
}

inline void increaseCounters(const bam1_t *b, const char *reconstructedReference, const int &minQualBase, int MAXLENGTH, float **mm5p, float **mm3p, float incval) {
    const char *alphabetHTSLIB = "NACNGNNNTNNNNNNN";
    char refeBase;
    char readBase;
    int qualBase;

    int i;

    int j = 0;
    for (i = 0; i < int(b->core.l_qseq); i++, j++) {
        refeBase = toupper(reconstructedReference[j]);
        readBase = toupper(alphabetHTSLIB[bam_seqi(bam_get_seq(b), i)]);  // b->core.l_qseq[i]);

        qualBase = int(bam_get_qual(b)[i]);

        if (refeBase == 'S') {  // don't care about soft clipped or indels
            continue;
        }

        if (refeBase == 'I') {  // don't care about soft clipped or indels
            // i--;
            continue;
        }

        if (refeBase == 'D') {  // deletion
            // j++;
            i--;
            continue;
        }

        if (qualBase < minQualBase)
            continue;

        if (refeBase == 'M') {  // match
            refeBase = readBase;
        }

        refeBase = refToChar[(unsigned char)refeBase];
        readBase = refToChar[(unsigned char)readBase];
	if(refeBase<4 && readBase <4){
	  int dist5p = i;
	  int dist3p = b->core.l_qseq - 1 - i;
	  
	  if (bam_is_rev(b)) {
	    refeBase = com[(unsigned char)refeBase];
	    readBase = com[(unsigned char)readBase];
	    // dist5p=int(al.QueryBases.size())-1-i;
	    dist5p = int(b->core.l_qseq) - 1 - i;
	    dist3p = i;
	  }
	  
	  if (dist5p < MAXLENGTH)
	    mm5p[dist5p][toIndex[(unsigned char)refeBase][(unsigned char)readBase]] += incval;
	  if (dist3p < MAXLENGTH)
	    mm3p[dist3p][toIndex[(unsigned char)refeBase][(unsigned char)readBase]] += incval;
        }
    }
}

//this function will not get a commen
void mysuperduper_function(triple &t, size_t old_m, size_t new_m) {
  if (t.rlens == NULL || !(old_m < new_m)) {
    fprintf(stderr, "\t-> Error: invalid state (t.rlens NULL or old_m >= new_m), will exit\n");
    exit(1);
  }
  if ((size_t)t.rlens_m != old_m) {
    fprintf(stderr, "\t-> Error: t.rlens_m does not match old_m, will exit\n");
    exit(1);
  }
  size_t *tmp = new size_t[new_m];
  memset(tmp, 0, new_m * sizeof(size_t));
  memcpy(tmp, t.rlens, t.rlens_m * sizeof(size_t));
  delete [] t.rlens;
  
  t.rlens = tmp;
  t.rlens_m = new_m;
}

int damage::damage_analysis(bam1_t *b, int which, float incval) {
  size_t rlen = (size_t)b->core.l_qseq;
  //  fprintf(stderr,"\t-> incval: %f\n",incval);
  //ok we need to do something
  if (rlen + 10 >= temp_len) {//so lets be sure,
    temp_len = b->core.l_qseq+10;//and then be really sure
    kroundup32(temp_len);
    free(reconstructedTemp);
    reconstructedTemp = (char *)calloc(temp_len, 1);
    
  }
  memset(reconstructedTemp, 0, temp_len);//maybe bottleneck, should not be needed.
  
  if (assoc.find(which) == assoc.end()) {
    triple val = {0, getmatrix(MAXLENGTH, 16), getmatrix(MAXLENGTH, 16),new size_t[temp_len],temp_len};
    memset(val.rlens, 0, temp_len * sizeof(size_t));
    assoc[which] = val;
    //mm5pF = val.mm5pF;
    //mm3pF = val.mm3pF;
    //    fprintf(stderr,"has added which: %d\n",which);
  }

  
  std::map<int, triple>::iterator it = assoc.find(which);
  //so lets make sure that 
  if (rlen +10 >= it->second.rlens_m) {
    size_t new_m = rlen + 10;
    kroundup32(new_m);
    mysuperduper_function(it->second, it->second.rlens_m, new_m);
  }
  
  it->second.nalign++;
  it->second.rlens[rlen]++;
  //  fprintf(stderr,"er vi her fprintf%zu rlen: %zu\n",it->second.nalign,rlen);
  reconstructRefWithPosHTS(b, reconstructedReference, reconstructedTemp);
  increaseCounters(b, reconstructedReference.first->s, minQualBase, MAXLENGTH, it->second.mm5pF, it->second.mm3pF, incval);
  return 0;
}

void damage::write(char *fname, bam_hdr_t *hdr) {
    // fprintf(stderr,"Dumping asso.size(): %zu\n",assoc.size());
  const char *outname = fname ? fname : "metaout";
    kstring_t kstr;
    kstr.l = kstr.m = 0;
    kstr.s = NULL;
    char onam[1024];
    snprintf(onam, 1024, "%s.res.gz", outname);
    fprintf(stderr, "\t-> Will dump: \'%s\' this contains damage patterns for: %zu items\n", onam, assoc.size());
    BGZF *fp = my_bgzf_open(onam, nthreads);

    for (std::map<int, triple>::iterator it = assoc.begin(); it != assoc.end(); it++) {
        if (it->second.nalign == 0)  // should never happen
            continue;
        if (hdr != NULL){
	  if (it->first < 0 || it->first >= hdr->n_targets) {
	    fprintf(stderr, "Invalid target index: %d\n", it->first);
	    exit(1);
	  }
	  ksprintf(&kstr, "%s\t%zu", hdr->target_name[it->first], it->second.nalign);
        }else
            ksprintf(&kstr, "%zu", it->second.nalign);
        for (int l = 0; l < MAXLENGTH; l++) {
            for (int i = 0; i < 16; i++)
                ksprintf(&kstr, "\t%.0f", it->second.mm5pF[l][i]);
        }
        for (int l = 0; l < MAXLENGTH; l++) {
            for (int i = 0; i < 16; i++)
                ksprintf(&kstr, "\t%.0f", it->second.mm3pF[l][i]);
        }
        ksprintf(&kstr, "\n");
        my_bgzf_write(fp, kstr.s, kstr.l);
        kstr.l = 0;
    }
    bgzf_close(fp);
    free(kstr.s);
}

//default output in rlens is ref bin:count[], FLAT_OUT 1 is ref tab bin tab count newline
void damage::bwrite(char *fname,int FLAT_OUT = 0) {

    char onam[1024];
    snprintf(onam, 1024, "%s.bdamage.gz", fname);
    fprintf(stderr, "\t-> Will dump: \'%s\' this contains damage patterns for: %zu items\n", onam, assoc.size());
    BGZF *fp = my_bgzf_open(onam, nthreads);
    if (bdamage_write_header(fp, MAXLENGTH) != 0) {
        fprintf(stderr, "\t-> Problem writing to file\n");
        exit(1);
    }

    for (std::map<int, triple>::iterator it = assoc.begin(); it != assoc.end(); it++) {
        if (it->second.nalign == 0)  // should never happen
            continue;
        if (bdamage_write_record_header(fp, it->first, it->second.nalign) != 0) {
            fprintf(stderr, "\t-> Problem writing to file\n");
            exit(1);
        }
        for (int l = 0; l < MAXLENGTH; l++)
            my_bgzf_write(fp, it->second.mm5pF[l], sizeof(float) * 16);

        for (int l = 0; l < MAXLENGTH; l++)
            my_bgzf_write(fp, it->second.mm3pF[l], sizeof(float) * 16);
    }
    bgzf_close(fp);

    snprintf(onam, 1024, "%s.rlens.gz", fname);
    fprintf(stderr, "\t-> Will dump: \'%s\' this contains read length distributions for: %zu items\n", onam, assoc.size());
    fp = my_bgzf_open(onam, nthreads);
    kstring_t kstr3000;
    kstr3000.s = NULL;
    kstr3000.l = kstr3000.m = 0;
    if(FLAT_OUT ==0 )
      ksprintf(&kstr3000,"id\trlen:count\n");
    else
      ksprintf(&kstr3000,"ID\trlen\tcount\n");
    for (std::map<int, triple>::iterator it = assoc.begin(); it != assoc.end(); it++) {
        if (it->second.nalign == 0)  // should never happen
            continue;
	if(FLAT_OUT==0)
	  ksprintf(&kstr3000,"%d",it->first);
	for(size_t i=0;i<it->second.rlens_m;i++)
	  if(it->second.rlens[i]>0){
	    if(FLAT_OUT == 0)
	      ksprintf(&kstr3000,"\t%zu:%zu",i,it->second.rlens[i]);
	    else
	      ksprintf(&kstr3000,"%d\t%zu\t%zu\n",it->first,i,it->second.rlens[i]);
	  }
	if(FLAT_OUT==0)
	  ksprintf(&kstr3000,"\n");
	if(kstr3000.l>1000000){
	  my_bgzf_write(fp,kstr3000.s,kstr3000.l);
	  kstr3000.l  = 0;
	}
	  
    }
    my_bgzf_write(fp,kstr3000.s,kstr3000.l);
    if(kstr3000.l>0)
      free(kstr3000.s);
    kstr3000.l  = 0;
    bgzf_close(fp);
}

int printinfo(FILE *fp) {
    fprintf(fp, "./profile <options>  [in BAM file]\nThis program reads a BAM file and produces a deamination profile for the 5' and 3' ends\n");
    fprintf(fp, "Other options:\n\t-minq INT\n\t-minl INT\n\t-length INT\n\t-paired\n");
    return 0;
}

int printresults_grenaud2(FILE *fp, float **mm5p, int lengthMaxToPrint) {
    fprintf(fp, "pos\tA>C\tA>G\tA>T\tC>A\tC>G\tC>T\tG>A\tG>C\tG>T\tT>A\tT>C\tT>G\n");
    for (int l = 0; l < lengthMaxToPrint; l++) {
        fprintf(fp, "%*d\t", int(log10(lengthMaxToPrint)) + 1, l);
        for (int n1 = 0; n1 < 4; n1++) {
            float totalObs = 0.0;
            for (int n2 = 0; n2 < 4; n2++)
                totalObs += mm5p[l][4 * n1 + n2];

            for (int n2 = 0; n2 < 4; n2++) {
                if (n1 == n2)
                    continue;
		if(totalObs>0)
		  fprintf(fp, "%*.*f", 1 + 5 + 1, 5, std::max(0.0, double(mm5p[l][4 * n1 + n2]) / double(totalObs)));
		else
		  fprintf(fp,"0.0");
                if (!(n1 == 3 && n2 == 2))
                    fprintf(fp, "\t");
            }
        }
        fprintf(fp, "\n");
    }
    return 0;
}

void damage::printit(FILE *fp, int l) {
  fprintf(fp,"Printing mismatchmatric for first entry\n");
  if(assoc.size()==0)
    return;
  auto it = assoc.begin();
  printresults_grenaud2(fp, it->second.mm5pF, l);
  printresults_grenaud2(fp, it->second.mm3pF, l);
}

#ifdef __WITH_MAIN__
int main(int argc, char *argv[]) {
    int MAXLENGTH = 1000;
    int lengthMaxToPrint = 5;
    int minQualBase = 0;
    int minLength = 35;
    int quiet = 0;
    htsFile *fp = NULL;
    if (argc == 1 || (argc == 2 && (strcasecmp(argv[1], "--help") == 0))) {
        printinfo(stderr);
        return 0;
    }

    for (int i = 1; i < (argc - 1); i++) {  // all but the last 3 args
        if (strcasecmp(argv[i], "-q") == 0) {
            quiet = 1;
            continue;
        }
        if (strcasecmp(argv[i], "-minq") == 0) {
            minQualBase = atoi(argv[i + 1]);
            i++;
            continue;
        }
        if (strcasecmp(argv[i], "-minl") == 0) {
            minLength = atoi(argv[i + 1]);
            i++;
            continue;
        }
        if (strcasecmp(argv[i], "-length") == 0) {
            lengthMaxToPrint = atoi(argv[i + 1]);
            i++;
            continue;
        }
        fprintf(stderr, "Error: unknown option: %s\n", argv[i]);
        return 1;
    }

    damage *dmg = new damage(5,1,0);
    char *bamfiletopen = argv[argc - 1];

    ;
    bam1_t *b;
    bam_hdr_t *h;

    if (((fp = sam_open_format(bamfiletopen, "r", NULL))) == NULL) {
        fprintf(stderr, "Could not open input BAM file: %s\n", bamfiletopen);
        return 1;
    }

    if (((h = sam_hdr_read(fp))) == NULL) {
        fprintf(stderr, "Could not read header for: %s\n", bamfiletopen);
        return 1;
    }
    b = bam_init1();

    while (sam_read1(fp, h, b) >= 0) {
        if (bam_is_unmapped(b)) {
            if (!quiet)
                fprintf(stderr, "skipping: %s unmapped \n");
            continue;
        }
        if (bam_is_failed(b)) {
            if (!quiet)
                fprintf(stderr, "skipping: %s failed \n");
            continue;
        }
        if (b->core.l_qseq < minLength) {
            if (!quiet)
                fprintf(stderr, "skipping: %s too short \n");
            continue;
        }
        if (bam_is_paired(b)) {
            if (!quiet)
                fprintf(stderr, "skipping: %s  is paired (can be considered using the -paired flag\n", bam_get_qname(b));
            continue;
        }

        dmg->damage_analysis(b, 0,1);
    }

    sam_hdr_destroy(h);
    bam_destroy1(b);
    sam_close(fp);
    fprintf(stderr, "nalign: %zu\n", dmg->assoc.begin()->second.nalign);
    std::map<int,triple>::iterator it = dmg->assoc.begin();
    assert(it!=dmg->assoc.end());
    triple trpl = it->second;
    printresults_grenaud2(stdout, trpl.mm5pF, lengthMaxToPrint);
    printresults_grenaud2(stdout, trpl.mm3pF, lengthMaxToPrint);
    for (int i = 0; 0 & i < 16; i++)
        fprintf(stdout, "%zu\t", dmg->mm5pF[0][i]);
    destroy_damage(dmg);
    return 0;
}

#endif

std::map<int, double *> load_bdamage3(const char *fname, int howmany) {
    //  fprintf(stderr,"./metadamage print file.bdamage.gz [-names file.gz -bam file.bam]\n");
    const char *infile = fname;
    //  fprintf(stderr,"infile: %s howmany: %d \n",infile,howmany);

    BGZF *bgfp = NULL;

    if (((bgfp = bgzf_open(infile, "r"))) == NULL) {
        fprintf(stderr, "Could not open input BDamage file: %s\n", infile);
        exit(1);
    }

    std::map<int, double *> retmap;

    int version, printlength;
    if (bdamage_read_header(bgfp, &version, &printlength) != 0) {
        fprintf(stderr, "\t-> Problem reading bdamage file: %s\n", infile);
        exit(1);
    }

    if (howmany > printlength) {
        fprintf(stderr, "\t-> Problem binary file has data for: %d positions, but you are requesting merge with: %d positions \n", printlength, howmany);
        fprintf(stderr, "\t-> Solutions set -howmany to lower value\n");
        exit(1);
    }

    int ref_id;
    size_t ref_nal;

    while (1) {
        int rc = bdamage_read_record_header(bgfp, version, &ref_id, &ref_nal);
        if (rc == 0)
            break;
        if (rc < 0) {
	  fprintf(stderr,"\t-> Tralala file looks corrupt\n");
	  exit(1);
	}

        double *formap = new double[1 + 3 * howmany];
        for (int i = 0; i < 1 + 3 * howmany; i++)
            formap[i] = 0.0;
        //    fprintf(stderr,"formap: %p\n",formap);
        int incer = 0;
        formap[incer++] = (double)ref_nal;
	float data[16];
        for (int at = 0; at < printlength; at++) {
            my_bgzf_read(bgfp, data, sizeof(float) * 16);
            float flt[16];                 // this will contain the float representation of counts
            for (int i = 0; i < 4; i++) {  // loop over A*,C*,G*,T*
                double tsum = 0;
                for (int j = 0; j < 4; j++) {  // tsum is the sum of *A,*C,*G,*T
                    tsum += data[i * 4 + j];
                    flt[i * 4 + j] = data[i * 4 + j];
                }
                if (tsum == 0)
                    tsum = 1;
                for (int j = 0; j < 4; j++)
                    flt[i * 4 + j] /= tsum;  // now rescale such that *A+*C+*G+*T=1
            }
            if (at < howmany) {                        // carefull satan
                formap[incer++] = flt[7] * formap[0];  // flt[7] := CT

                for (int n = 0; n < 4; n++)
                    for (int j = 0; j < 4; j++)
                        if (n != j)
                            formap[1 + 2 * howmany + at] += flt[n * 4 + j];  // we add all mutations after format[1+ct+ga]
                formap[1 + 2 * howmany + at] -= flt[7];                      // we dont want to add the ct, so we subtract
            }
        }
        for (int at = 0; at < printlength; at++) {
            my_bgzf_read(bgfp, data, sizeof(float) * 16);

            float flt[16];
            for (int i = 0; i < 4; i++) {
                double tsum = 0;
                for (int j = 0; j < 4; j++) {
                    tsum += data[i * 4 + j];
                    flt[i * 4 + j] = data[i * 4 + j];
                }
                if (tsum == 0) tsum = 1;
                for (int j = 0; j < 4; j++)
                    flt[i * 4 + j] /= tsum;
            }
            if (at < howmany) {  // carefull satan
                formap[incer++] = flt[8] * formap[0];

                for (int n = 0; n < 4; n++)
                    for (int j = 0; j < 4; j++)
                        if (n != j)
                            formap[1 + 2 * howmany + at] += flt[n * 4 + j];                      // we add all mutations after format[1+ct+ga]
                formap[1 + 2 * howmany + at] -= flt[8];                                          // we dont want to add the ga, so we subtract
                formap[1 + 2 * howmany + at] = formap[1 + 2 * howmany + at] / 10.0 * formap[0];  // previously we were dividing with 22?, I think it should be 10,
            }
        }
        for (int i = 0; 0 && i < 2 * howmany; i++)
            fprintf(stdout, "[%d] %f\n", i, formap[i]);
        retmap[ref_id] = formap;
    }
    //  exit(0);
    if (bgfp)
        bgzf_close(bgfp);
    fprintf(stderr, "\t-> Done loading binary bdamage.gz file. It contains: %zu\n", retmap.size());
    for (std::map<int, double *>::iterator it = retmap.begin(); 0 && it != retmap.end(); it++)
        fprintf(stderr, "it->second:%p\n", it->second);

    return retmap;
}

std::map<int, mydataD> load_bdamage_full(const char *fname, int &printlength) {
    //  fprintf(stderr,"./metadamage print file.bdamage.gz [-names file.gz -bam file.bam]\n");
    const char *infile = fname;
    //  fprintf(stderr,"infile: %s howmany: %d \n",infile,howmany);

    BGZF *bgfp = NULL;

    if (((bgfp = bgzf_open(infile, "r"))) == NULL) {
        fprintf(stderr, "Could not open input BDamage file: %s\n", infile);
        exit(1);
    }

    std::map<int, mydataD> retmap;
    printlength = 0;
    int version;
    if (bdamage_read_header(bgfp, &version, &printlength) != 0) {
        fprintf(stderr, "\t-> Problem reading bdamage file: %s\n", infile);
        exit(1);
    }

    int ref_id;
    size_t ref_nal;

    while (1) {
        int rc = bdamage_read_record_header(bgfp, version, &ref_id, &ref_nal);
        if (rc == 0)
            break;
        if (rc < 0) {
	  fprintf(stderr,"\t-> Tralala looks like a corrupt file\n");
	  exit(1);
	}
        mydataD md;
	md.howmany = printlength;
        md.fwD = new double[16 * printlength];
        md.bwD = new double[16 * printlength];
        md.nal = ref_nal;

        float tmp[16];
        for (int i = 0; i < printlength; i++) {
            my_bgzf_read(bgfp, tmp, sizeof(float) * 16);
            for (int ii = 0; ii < 16; ii++)
                md.fwD[i * 16 + ii] = tmp[ii];
        }

        for (int i = 0; i < printlength; i++) {
            my_bgzf_read(bgfp, tmp, sizeof(float) * 16);
            for (int ii = 0; ii < 16; ii++)
                md.bwD[i * 16 + ii] = tmp[ii];
        }
        retmap[ref_id] = md;
    }

    if (bgfp)
        bgzf_close(bgfp);
    fprintf(stderr, "\t-> Done loading binary bdamage.gz file. It contains: %zu\n", retmap.size());
#if 0
  for(std::map<int,mydata>::iterator it = retmap.begin();it!=retmap.end();it++)
    fprintf(stderr,"it->second:%p\n",it->second);
#endif
    return retmap;
}

std::map<int, mydata2> load_lcastat(const char *fname,int skipfirstline,int *nstat_dims) {
    //  fprintf(stderr,"./metadamage print file.bdamage.gz [-names file.gz -bam file.bam]\n");
    //  fprintf(stderr,"fname: %s howmany: %d \n",fname,howmany);

    gzFile fp = Z_NULL;

    if (((fp = gzopen(fname, "r"))) == NULL) {
        fprintf(stderr, "Could not open input lcastat file: %s\n", fname);
        exit(1);
    }

    std::map<int, mydata2> retmap;
    char buffer[4096];
    int atline = 0;
    int detected_dims = -1;
    while (gzgets(fp, buffer, 4096)) {
      atline++;
      if(skipfirstline>0&&atline==1)
	continue;
      char *saveptr = NULL;
      char *tok = strtok_r(buffer, "\t\r\n", &saveptr);
      if(tok==NULL)
        continue;
      int taxid = atoi(tok);

      tok = strtok_r(NULL, "\t\r\n", &saveptr);
      if(tok==NULL)
        continue;

      mydata2 md;
      md.nreads = strtoull(tok, NULL, 10);

      double values[8] = {0,0,0,0,0,0,0,0};
      int nvals = 0;
      while((tok = strtok_r(NULL, "\t\r\n", &saveptr))!=NULL && nvals<8){
        char *endptr = NULL;
        double val = strtod(tok, &endptr);
        while(endptr && *endptr && isspace((unsigned char)*endptr))
          endptr++;
        if(endptr==tok || (endptr && *endptr!='\0'))
          break;
        values[nvals++] = val;
      }
      if(nvals<4){
        fprintf(stderr,"\t-> Warning: malformed lcastat line %d in %s (found %d numeric stat fields, expected at least 4), skipping\n",atline,fname,nvals);
        continue;
      }
      if(nvals%2!=0)
        nvals--;
      if(nvals<4)
        nvals = 4;
      int line_dims = nvals>=8 ? 8 : 4;
      if(detected_dims==-1)
        detected_dims = line_dims;
      int use_dims = detected_dims;

      md.data = new double[use_dims];
      for (int i = 0; i < use_dims; i++)
        md.data[i] = 0.0;
      for (int i = 0; i < use_dims && i < nvals; i++)
        md.data[i] = values[i];

      retmap[taxid] = md;
    }

    if (fp)
        gzclose(fp);

    if(detected_dims==-1)
      detected_dims = 4;
    if(nstat_dims)
      *nstat_dims = detected_dims;
    fprintf(stderr, "\t-> Done loading lcastat file It contains: %zu (stat_dims=%d)\n", retmap.size(), detected_dims);
    for (std::map<int, mydata2>::iterator it = retmap.begin(); 0 && it != retmap.end(); it++)
        fprintf(stderr, "%d->(%zu,%f,%f,%f,%f)\n", it->first, it->second.nreads, it->second.data[0], it->second.data[1], it->second.data[2], it->second.data[3]);

    return retmap;
}

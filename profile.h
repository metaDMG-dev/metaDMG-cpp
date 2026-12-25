#pragma once
#include <htslib/hts.h>  // for kstring_t
#include <htslib/sam.h>  // for bam1_t, bam_hdr_t, BAM_FDUP, BAM_FPAIRED
#include <stdio.h>       // for FILE
#include <stdlib.h>      // for calloc, free, NULL, size_t
#include <zlib.h>        // for gzFile

#include <map>     // for map
#include <vector>  // for vector

#define bam_is_sec(b) (((b)->core.flag & BAM_FSECONDARY) != 0)
#define bam_is_supp(b) (((b)->core.flag & BAM_FSUPPLEMENTARY) != 0)
#define bam_is_paired(b) (((b)->core.flag & BAM_FPAIRED) != 0)
#define bam_is_rmdup(b) (((b)->core.flag & BAM_FDUP) != 0)
#define bam_is_qcfailed(b) (((b)->core.flag & BAM_FQCFAIL) != 0)
#define bam_is_unmapped(b) (((b)->core.flag & BAM_FUNMAP) != 0)
#define bam_is_read1(b) (((b)->core.flag & BAM_FREAD1) != 0)
#define bam_is_failed(b) (bam_is_qcfailed(b) || bam_is_rmdup(b) || bam_is_supp(b))

typedef struct {
  size_t nalign;  // number of alignments
  float **mm5pF;
  float **mm3pF;
  size_t *rlens; //this is the counts. Not hashmap to speed up things
  size_t rlens_m; // the length of the above. surprise
} triple;

class damage {
    char *reconstructedTemp;

   public:
    int nthreads;
    int MAXLENGTH;
    int minQualBase;  // currently not set; should be set in init_damage
    int nclass;
    std::pair<kstring_t *, std::vector<int> > reconstructedReference;
    std::map<int, triple> assoc;
    void write(char *prefix, bam_hdr_t *hdr);
  void bwrite(char *prefix,int FLAT_OUT);
    int damage_analysis(bam1_t *b, int whichclass, float incval);
    void printit(FILE *fp, int l);
  size_t temp_len;//<- this is the maxlenght of the reconstructed reference etc. This might be updated to a higher value.
  //also when we initialize a new rlens for a ref/taxid that will be used. 
    damage(int maxlen, int nthd, int minqb) {
        temp_len = 512;
        MAXLENGTH = maxlen;
        minQualBase = minqb;
        nthreads = nthd;
        reconstructedTemp = (char *)calloc(temp_len, 1);
        kstring_t *kstr = new kstring_t;
        kstr->l = kstr->m = 0;
        kstr->s = NULL;
        reconstructedReference.first = kstr;
    }
    ~damage() { free(reconstructedTemp); }
};

void destroy_damage(damage *dmg);

std::map<int, double *> load_bdamage3(const char *fname, int howmany);

typedef struct {
  size_t nal;  // this is nalignements
  int howmany;
  double *fwD;
  double *bwD;
} mydataD;

typedef struct {
    size_t nreads;  // number of reads (from the lca stat file)
    double *data;
} mydata2;

std::map<int, mydataD> load_bdamage_full(const char *fname, int &printlength);
std::map<int, mydata2> load_lcastat(const char *fname,int skipfirstline,int *nstat_dims = NULL);
void reconstructRefWithPosHTS(const bam1_t *b, std::pair<kstring_t *, std::vector<int> > &pp, char *reconstructedTemp);
BGZF *my_bgzf_open(const char *name, int nthreads);

// bdamage.gz file format (see doc/formats.tex)
//  version 0: int32 MAXLENGTH, then per record int32 id, int32 nalign, float[16]*MAXLENGTH (5'), float[16]*MAXLENGTH (3')
//  version 1: char[8] magic "bdam1\0\0\0", int32 MAXLENGTH, then per record int32 id, int64 nalign, float tables as version 0
// The writer always writes version 1; the readers accept both.
#define BDAMAGE_VERSION 1
extern const char BDAMAGE_MAGIC[8];
// Reads the file header. Returns 0 on success, -1 on a read error or an unsupported version.
int bdamage_read_header(BGZF *fp, int *version, int *maxlength);
// Reads the id and alignment count of the next record. Returns 1 if a record was read, 0 at end of file, -1 if the file is truncated or corrupt.
int bdamage_read_record_header(BGZF *fp, int version, int *id, size_t *nalign);
// Write a version 1 header or record header. Return 0 on success, -1 on a write error.
int bdamage_write_header(BGZF *fp, int maxlength);
int bdamage_write_record_header(BGZF *fp, int id, size_t nalign);

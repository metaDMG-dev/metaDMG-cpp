// Alignment counts above INT32_MAX must survive a bdamage write/read round trip.
#include <cstdio>
#include <cstring>

#include <htslib/bgzf.h>

#include "profile.h"

float **getmatrix(size_t x, size_t y);

static const char *PREFIX = "test/bin/test_bdamage_nalign64";

static int write_bdamage(const size_t *counts, int n) {
    damage dmg(5, 1, 0);
    for (int id = 0; id < n; id++) {
        triple t = {counts[id], getmatrix(5, 16), getmatrix(5, 16), new size_t[16](), 16};
        dmg.assoc[id] = t;
    }
    char prefix[256];
    snprintf(prefix, sizeof(prefix), "%s", PREFIX);
    dmg.bwrite(prefix, 0);
    return 0;
}

int main() {
    const size_t counts[] = {3000000000ULL, 1000, 2147483647ULL, 2147483648ULL};
    const int n = sizeof(counts) / sizeof(counts[0]);
    write_bdamage(counts, n);

    char fname[256];
    snprintf(fname, sizeof(fname), "%s.bdamage.gz", PREFIX);
    int failed = 0;

    // the file starts with the version 1 magic
    BGZF *fp = bgzf_open(fname, "r");
    int version = -1, maxlength = -1;
    if (fp == NULL || bdamage_read_header(fp, &version, &maxlength) != 0 || version != 1 || maxlength != 5) {
        std::fprintf(stderr, "header: version %d maxlength %d; expected 1 and 5\n", version, maxlength);
        failed = 1;
    }
    if (fp)
        bgzf_close(fp);

    int printlength = 0;
    std::map<int, mydataD> full = load_bdamage_full(fname, printlength);
    std::map<int, double *> three = load_bdamage3(fname, 5);
    for (int id = 0; id < n; id++) {
        if (full.count(id) == 0 || full[id].nal != counts[id]) {
            std::fprintf(stderr, "load_bdamage_full id %d: got %zu, expected %zu\n", id, full.count(id) ? full[id].nal : 0, counts[id]);
            failed = 1;
        }
        if (three.count(id) == 0 || three[id][0] != (double)counts[id]) {
            std::fprintf(stderr, "load_bdamage3 id %d: got %f, expected %zu\n", id, three.count(id) ? three[id][0] : 0.0, counts[id]);
            failed = 1;
        }
    }
    for (std::map<int, mydataD>::iterator it = full.begin(); it != full.end(); it++) {
        delete[] it->second.fwD;
        delete[] it->second.bwD;
    }
    for (std::map<int, double *>::iterator it = three.begin(); it != three.end(); it++)
        delete[] it->second;

    // an unknown version is refused
    char bad[256];
    snprintf(bad, sizeof(bad), "%s.bad.gz", PREFIX);
    BGZF *out = bgzf_open(bad, "w");
    const char magic2[8] = {'b', 'd', 'a', 'm', '2', '\0', '\0', '\0'};
    const int ml = 5;
    if (out == NULL || bgzf_write(out, magic2, 8) != 8 || bgzf_write(out, &ml, sizeof(int)) != sizeof(int)) {
        std::fprintf(stderr, "could not write %s\n", bad);
        return 1;
    }
    bgzf_close(out);
    fp = bgzf_open(bad, "r");
    if (bdamage_read_header(fp, &version, &maxlength) == 0) {
        std::fprintf(stderr, "a file with magic bdam2 was accepted\n");
        failed = 1;
    }
    bgzf_close(fp);

    remove(fname);
    remove(bad);
    snprintf(fname, sizeof(fname), "%s.rlens.gz", PREFIX);
    remove(fname);

    if (failed)
        return 1;
    std::puts("bdamage 64-bit alignment count test passed");
    return 0;
}

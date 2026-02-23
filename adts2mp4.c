#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "adts2mp4.h"

static void w32(FILE *f, unsigned int v) {
    fputc((v >> 24) & 0xFF, f); fputc((v >> 16) & 0xFF, f);
    fputc((v >> 8) & 0xFF, f);  fputc(v & 0xFF, f);
}

static void w16(FILE *f, unsigned int v) {
    fputc((v >> 8) & 0xFF, f); fputc(v & 0xFF, f);
}

static void w8(FILE *f, unsigned int v) {
    fputc(v & 0xFF, f);
}

static void w_str(FILE *f, const char *s) {
    fwrite(s, 1, 4, f);
}

static int get_sr_index(int sr) {
    int srs[] = {96000, 88200, 64000, 48000, 44100, 32000, 24000, 22050, 16000, 12000, 11025, 8000};
    for (int i=0; i<12; i++) if (srs[i] == sr) return i;
    return 4;
}

int convert_adts_to_m4a(const char *adts_path, const char *m4a_path, int ext_sr, int core_sr, int channels) {
    FILE *fin = fopen(adts_path, "rb");
    if (!fin) return -1;

    /* Pass 1: count frames and sizes */
    unsigned int max_frames = 10000;
    unsigned int *sizes = (unsigned int*)malloc(max_frames * sizeof(unsigned int));
    unsigned int num_frames = 0;
    long total_payload_size = 0;

    unsigned char hdr[7];
    while (fread(hdr, 1, 7, fin) == 7) {
        if (hdr[0] != 0xFF || (hdr[1] & 0xF0) != 0xF0) {
            break; /* Not ADTS sync */
        }
        unsigned int frame_len = ((hdr[3] & 3) << 11) | (hdr[4] << 3) | (hdr[5] >> 5);
        unsigned int payload_len = frame_len - 7;
        
        if (num_frames >= max_frames) {
            max_frames *= 2;
            sizes = (unsigned int*)realloc(sizes, max_frames * sizeof(unsigned int));
        }
        sizes[num_frames++] = payload_len;
        total_payload_size += payload_len;
        fseek(fin, payload_len, SEEK_CUR);
    }
    
    if (num_frames == 0) {
        fclose(fin);
        free(sizes);
        return -2;
    }

    FILE *fout = fopen(m4a_path, "wb");
    if (!fout) {
        fclose(fin);
        free(sizes);
        return -3;
    }

    /* ftyp */
    w32(fout, 0x20); w_str(fout, "ftyp"); w_str(fout, "M4A "); w32(fout, 0); 
    w_str(fout, "M4A "); w_str(fout, "mp42"); w_str(fout, "isom"); w_str(fout, "0000");

    unsigned int duration = num_frames * 1024;
    if (ext_sr != core_sr) {
        /* dual rate */
        duration *= 2;
    }

    /* ASC Generation - Explicit Backward Compatible */
    unsigned char asc[16];
    int asc_len = 0;
    
    int ext_idx = get_sr_index(ext_sr);
    int core_idx = get_sr_index(core_sr);

    /* Core: AAC-LC (2) */
    /* asc[0]: AOT (5 bits) | core_idx upper 3 bits */
    asc[0] = (2 << 3) | (core_idx >> 1);
    /* asc[1]: core_idx lower 1 bit | channels (4 bits) | GASpecific (3 bits: 0,0,0) */
    asc[1] = ((core_idx & 1) << 7) | (channels << 3) | 0x00;
    
    /* Extension: SBR */
    /* Sync 0x2b7 (11 bits) = 010 1011 0111 */
    /* ext AOT = 5 (5 bits) = 00101 */
    /* sbrPresent = 1 (1 bit) */
    /* ext_idx = 4 bits */
    unsigned int ext_bits = (0x2b7 << 10) | (5 << 5) | (1 << 4) | (ext_idx);
    /* ext_bits takes 11 + 5 + 1 + 4 = 21 bits. We pad to 24 bits (3 bytes) */
    ext_bits <<= 3;  
    
    asc[2] = (ext_bits >> 16) & 0xFF; /* Should be 0x56 for 44.1 */
    asc[3] = (ext_bits >> 8) & 0xFF;  /* Should be 0xE5 for 44.1 */
    asc[4] = ext_bits & 0xFF;         /* Should be 0xA0 for 44.1 */
    asc_len = 5;

    /* Track/Atom Size Calculations */
    int esds_size = 37 + asc_len;
    int stsd_size = 16 + 36 + esds_size; /* 16 for stsd base, 36 for mp4a base */
    int stts_size = 24;
    int stsc_size = 28;
    int stsz_size = 20 + num_frames * 4;
    int stco_size = 16 + num_frames * 4;
    int stbl_size = 8 + stsd_size + stts_size + stsc_size + stsz_size + stco_size;
    
    int minf_size = 8 + 16 + 36 + stbl_size; /* smhd = 16, dinf = 36 */
    int mdia_size = 8 + 32 + 33 + minf_size; /* mdhd = 32, hdlr = 33 */
    int trak_size = 8 + 92 + mdia_size; /* tkhd = 92 */
    int moov_size = 8 + 108 + trak_size; /* mvhd = 108 */

    /* moov */
    w32(fout, moov_size); w_str(fout, "moov");
      w32(fout, 108); w_str(fout, "mvhd"); 
        w32(fout, 0); /* v/f */
        w32(fout, 0); w32(fout, 0); /* c/m time */
        w32(fout, ext_sr); w32(fout, duration); 
        w32(fout, 0x00010000); w16(fout, 0x0100); w16(fout, 0);
        w32(fout, 0); w32(fout, 0);
        for(int i=0; i<9; i++) w32(fout, (i==0||i==4||i==8)?0x00010000:0);
        for(int i=0; i<6; i++) w32(fout, 0);
        w32(fout, 2); /* next track id */
      
      w32(fout, trak_size); w_str(fout, "trak");
        w32(fout, 92); w_str(fout, "tkhd");
          w32(fout, 0x00000007); /* flags: enabled/inmovie/inpreview */
          w32(fout, 0); w32(fout, 0); /* c/m time */
          w32(fout, 1); /* track id */
          w32(fout, 0); w32(fout, duration);
          for(int i=0; i<2; i++) w32(fout, 0);
          w16(fout, 0); w16(fout, 0); w16(fout, 0x0100); w16(fout, 0);
          for(int i=0; i<9; i++) w32(fout, (i==0||i==4||i==8)?0x00010000:0);
          w32(fout, 0); w32(fout, 0); /* width/height */
        
        w32(fout, mdia_size); w_str(fout, "mdia");
          w32(fout, 32); w_str(fout, "mdhd");
            w32(fout, 0); /* v/f */
            w32(fout, 0); w32(fout, 0); /* c/m time */
            w32(fout, ext_sr); w32(fout, duration);
            w16(fout, 0x55C4); w16(fout, 0); /* lang=und */
          
          w32(fout, 33); w_str(fout, "hdlr");
            w32(fout, 0); /* v/f */
            w32(fout, 0); w_str(fout, "soun");
            for(int i=0; i<3; i++) w32(fout, 0);
            w8(fout, 0); /* string (empty) */
          
          w32(fout, minf_size); w_str(fout, "minf");
            w32(fout, 16); w_str(fout, "smhd");
              w32(fout, 0); w16(fout, 0); w16(fout, 0);
            w32(fout, 36); w_str(fout, "dinf");
              w32(fout, 28); w_str(fout, "dref");
                w32(fout, 0); w32(fout, 1);
                w32(fout, 12); w_str(fout, "url "); w32(fout, 1);
            
            w32(fout, stbl_size); w_str(fout, "stbl");
              w32(fout, stsd_size); w_str(fout, "stsd");
                w32(fout, 0); w32(fout, 1); /* v/f, entry count */
                w32(fout, stsd_size - 16); w_str(fout, "mp4a");
                  w32(fout, 0); w16(fout, 0); w16(fout, 1); /* dref_idx */
                  w16(fout, 0); w16(fout, 0); /* ver, rev */
                  w32(fout, 0); w16(fout, channels); w16(fout, 16); /* chan, sample_size */
                  w16(fout, 0); w16(fout, 0); /* packet_size */
                  w32(fout, ext_sr << 16); /* sample_rate */
                  
                  /* esds */
                  w32(fout, esds_size); w_str(fout, "esds");
                    w32(fout, 0); /* v/f */
                    w8(fout, 0x03); /* ES_Descr */
                    w8(fout, 23 + asc_len); /* len */
                    w16(fout, 0); /* ES_ID */
                    w8(fout, 0);  /* flags */
                    
                    w8(fout, 0x04); /* DecConfig */
                    w8(fout, 15 + asc_len); /* len */
                    w8(fout, 0x40); /* mp4 audio */
                    w8(fout, 0x15); /* stream type */
                    w8(fout, 0); w16(fout, 0); /* buf size */
                    w32(fout, 0); w32(fout, 0); /* br max, avg */
                    
                    w8(fout, 0x05); /* DecSpecificInfo */
                    w8(fout, asc_len); /* len */
                    for(int i=0; i<asc_len; i++) w8(fout, asc[i]);
                    
                    w8(fout, 0x06); /* SLConfig */
                    w8(fout, 1);
                    w8(fout, 2);
              
              /* stts */
              w32(fout, stts_size); w_str(fout, "stts");
                w32(fout, 0); w32(fout, 1);
                w32(fout, num_frames); 
                w32(fout, (ext_sr==core_sr) ? 1024 : 2048);
              
              /* stsc */
              w32(fout, stsc_size); w_str(fout, "stsc");
                w32(fout, 0); w32(fout, 1);
                w32(fout, 1); w32(fout, 1); w32(fout, 1); /* first, samples/chunk, desc_id */

              /* stsz */
              w32(fout, stsz_size); w_str(fout, "stsz");
                w32(fout, 0); w32(fout, 0); w32(fout, num_frames);
                for(unsigned int i=0; i<num_frames; i++) w32(fout, sizes[i]);
              
              /* stco */
              w32(fout, stco_size); w_str(fout, "stco");
                w32(fout, 0); w32(fout, num_frames);
                /* We will calculate offsets after header. Mdat starts immediately after moov. */
                unsigned int current_offset = moov_size + 32 + 8; /* 32 for ftyp, 8 for mdat header */
                for(unsigned int i=0; i<num_frames; i++) {
                    w32(fout, current_offset);
                    current_offset += sizes[i];
                }

    /* mdat */
    w32(fout, total_payload_size + 8); w_str(fout, "mdat");
    
    /* Pass 2: copy frames */
    fseek(fin, 0, SEEK_SET);
    for(unsigned int i=0; i<num_frames; i++) {
        if (fread(hdr, 1, 7, fin) != 7) break;
        int payload_len = sizes[i];
        unsigned char *buf = malloc(payload_len);
        if (fread(buf, 1, payload_len, fin) == (size_t)payload_len) {
            fwrite(buf, 1, payload_len, fout);
        }
        free(buf);
    }
    
    fclose(fin);
    fclose(fout);
    free(sizes);
    
    return 0;
}

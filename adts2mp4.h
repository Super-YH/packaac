#ifndef ADTS2MP4_H
#define ADTS2MP4_H

int convert_adts_to_m4a(const char *adts_path, const char *m4a_path, int ext_sr, int core_sr, int channels);

#endif

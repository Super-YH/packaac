/*
   Generic HE-AAC Encoder - Main Application
   
   Based on 3GPP Enhanced aacPlus ETSI-op Reference Encoder.
   Modified to support ADTS output and broader sample rate/bitrate configurations.
 */
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>

/* ADTS output support */
#include "adts.h"

#include "adts2mp4.h"

/* for WAV audio file support */
#include "au_channel.h"


#include "aacenc.h"
#include "downsample_FIR.h"
#include "sbr_main.h"

/* ETSI operators types and WMOPS measurement */
#include "typedef.h"
#include "count.h"

/* Profiling */
enum {
  SBR_ENC = 0,
  RESAMPLER,
  AAC_ENC
};

#ifdef WMOPS
#define MEASURE_MAIN_WORST_CASE
/*#define MEASURE_MAIN_AVERAGE*/
#endif

/* dynamic buffer of SBR that can be reused for resampling */
extern Word16 sbr_envRBuffer[];

#define CORE_DELAY   (1600)
#define INPUT_DELAY  ((CORE_DELAY)*2 +6*64-2048+1)     /* ((1600 (core codec)*2 (multi rate) + 6*64 (sbr dec delay) - 2048 (sbr enc delay) + magic*/
#define MAX_DS_FILTER_DELAY 70                         /* the additional max resampler filter delay (source fs)*/
#define CORE_INPUT_OFFSET_PS (0)  /* (96-64) makes AAC still some 64 core samples too early wrt SBR ... maybe -32 would be even more correct, but 1024-32 would need additional SBR bitstream delay by one frame */

#include <time.h>

/* Output format selection */
enum {
  OUTPUT_ADTS = 0,
  OUTPUT_MP4  = 1
};

/*
   Helper: format duration as HH:MM:SS.mmm
*/
static void formatTime(double seconds, char *buf, int bufSize)
{
  int h = (int)(seconds / 3600);
  int m = (int)((seconds - h * 3600) / 60);
  double s = seconds - h * 3600 - m * 60;
  if (h > 0)
    snprintf(buf, bufSize, "%d:%02d:%06.3f", h, m, s);
  else
    snprintf(buf, bufSize, "%d:%06.3f", m, s);
}

/*
  Protect AAC core low-bitrate spectral stability:
  cap synchronized core bandwidth to avoid too-high crossover that can
  create visible "holes" around the transition band.
*/
static Word32 limitCoreBandwidthByBitrate(Word32 requestedXover, Word32 bitrate, Word16 nChannels, int isSbr, int isAuto)
{
  Word32 bitsPerChannel;
  Word32 capped = requestedXover;

  test(); sub(1, 1);
  if (nChannels <= 0) {
    return requestedXover;
  }

  bitsPerChannel = ffr_Integer_Div(bitrate, nChannels);

  if (isSbr && !isAuto) {
    test(); sub(1, 1);
    if (bitsPerChannel <= 18000) {
      capped = S_min(capped, 7000);
    } else if (bitsPerChannel <= 24000) {
      capped = S_min(capped, 8200);
    } else if (bitsPerChannel <= 32000) {
      capped = S_min(capped, 9600);
    }
  } else {
    /* LC mode: allow up to 20kHz bandwidth even at low bitrates if requested or by default */
    capped = S_min(capped, 20000);
  }

  return capped;
}

static void printUsage(const char *progName)
{
  fprintf(stderr, "\nUsage: %s [options] <input.wav> <output.aac>\n", progName);
  fprintf(stderr, "\nOptions:\n");
  fprintf(stderr, "  -b <bitrate>    Bitrate in bps (default: 48000)\n");
  fprintf(stderr, "  -v <quality>    VBR Mode: Quality level 0-100 (overrides bitrate ABR for SBR RDO)\n");
  fprintf(stderr, "  -e <effort>     SBR RDO Search effort 0-10 (default: 5)\n");
  fprintf(stderr, "  -c <codec>      Codec mode: heaac, aaclc (default: heaac)\n");
  fprintf(stderr, "  -q <1-9>        Quality-based VBR (1:low, 5:std, 9:high). Overrides bitrate.\n");
  fprintf(stderr, "  -m <mode>       Channel mode: stereo, mono (default: auto)\n");
  fprintf(stderr, "  -f <format>     Output format: adts, mp4 (default: adts)\n");
  fprintf(stderr, "  -w <cutoff>     Bandwidth / Crossover frequency in Hz (default: auto)\n");
  fprintf(stderr, "  -t <mode>       TNS mode: 0:off, 1:short, 2:long, 3:both (default: 3)\n");
  fprintf(stderr, "  -P <level>      PNS level: 0:off, 1-10:intensity (default: 5)\n");
  fprintf(stderr, "  -V              Verbose mode for RDO decisions\n");
  fprintf(stderr, "  --no-is         Disable Intensity Stereo\n");
  fprintf(stderr, "  --no-ns         Disable Intra-SFB Noise Shaping\n");
  fprintf(stderr, "  -h              Show this help\n");
  fprintf(stderr, "\nExamples:\n");
  fprintf(stderr, "  %s -b 64000 -e 8 input.wav output.aac\n", progName);
  fprintf(stderr, "  %s -P 8 -v 80 -m stereo input.wav output.aac\n", progName);
  fprintf(stderr, "  %s -b 48000 -f mp4 input.wav output.m4a\n", progName);
  fprintf(stderr, "\n");
}

/*

input buffer (1ch)

|------------ 1537   -------------|-----|------ 2048 -----------------|
(core2sbr delay     )          ds     (read, core and ds area)
*/

static Word16 inputBuffer[(AACENC_BLOCKSIZE*2 + MAX_DS_FILTER_DELAY + INPUT_DELAY)*MAX_CHANNELS];
static UWord32 outputBuffer[(6144/8)*MAX_CHANNELS/(sizeof(Word32))];

static RESAMPLER_FIR_2_1 down2Sampler[MAX_CHANNELS];
static RESAMPLER_FIR_2_1 up2Sampler[MAX_CHANNELS];
static RESAMPLER_FIR_3_2 down3Sampler[MAX_CHANNELS];

Word32 cntId[MAXCOUNTERS]; /* global counters, may be used for profiling */


int main( int argc, char **argv )
{
  AACENC_CONFIG config;

  AuChanInfo inputInfo;
  hAudioChannel inputFile = NULL;
  AuChanType auType = TYPE_AUTODETECT ; /* must be set */
  AuChanMode auFlags = AU_CHAN_READ;
  AuChanError auError;

  FILE *adtsFile = NULL;
  char tempAdtsFileName[1024] = "";

  Word16 error;
  Flag   bEncodeMono = 0;
  Word16 ch;
  Word16 dummy;

  Word32 bitrate;
  Word16 nChannelsAAC, nChannelsSBR;
  Word32 sampleRateAAC;
  Word32 frmCnt = 0;
  Word16 bandwidth = 0;

  Word16 numAncDataBytes=0;
  UWord8 ancDataBytes[MAX_PAYLOAD_SIZE];

  Word32 numSamplesRead;
  Flag   bDingleRate = 0;
  Word16 coreWriteOffset = 0;
  Word16 coreReadOffset = 0;
  Word16 envWriteOffset = 0;
  Word16 envReadOffset = 0;
  Word16 writeOffset=INPUT_DELAY*MAX_CHANNELS;

  struct AAC_ENCODER *hAacEnc = NULL;
  struct SBR_ENCODER *hEnvEnc = NULL;

  Flag   bDoUpsample = 0;
  Flag   upsampleReadOffset = 0;

  Word16 inSamples;
  Flag   bDo32Resample = 0;
  Word16 nRuns;
  Word16 *resamplerScratch = sbr_envRBuffer;

  UWord32 numOutBytes = 0;
  Word32 i = 0;
  UWord8 *bitstreamOut = (UWord8*)outputBuffer;
  Word32 *nOutBytes = (Word32*)&numOutBytes;                         
  Word16 numEncSamples;
    
  Flag   downsample = 0;

  Flag   useSbrTool = 1;

  int outputFormat = OUTPUT_ADTS;  /* default output format */
  char *inputFileName = NULL;
  char *outputFileName = NULL;
  clock_t startClock;
  Word32 totalBytes = 0;


  Word16 vbrMode = 0;
  Word16 vbrQuality = 50;
  Word16 rdoEffort = 5;
  int    autoCodec = 1; /* Default to auto selection based on bitrate/quality */
  int    tnsMode = -1;
  float  lambda = 0.0f;
  int    qLevel = 0;
  Word16 verbose = 0;
  Word16 noIntensityStereo = 0;
  Word16 errorDiffusion = 1;

  fprintf(stderr,"\n");
  fprintf(stderr,"AAC-LC / HE-AAC Encoder  (Build %s)\n", __DATE__);

  /*
   * parse command line arguments (commercial-style flags)
   */
  bitrate = 96000;  /* default */
  
  {
    int argi;
    for (argi = 1; argi < argc; argi++) {
      if (argv[argi][0] == '-') {
        if (strcmp(argv[argi], "-b") == 0 && argi + 1 < argc) {
          bitrate = atoi(argv[++argi]);
          vbrMode = 0; /* setting bitrate switches back to ABR */
        }
        else if (strcmp(argv[argi], "-v") == 0 && argi + 1 < argc) {
          vbrQuality = atoi(argv[++argi]);
          vbrMode = 1; /* enable VBR mode */
        }
        else if (strcmp(argv[argi], "-e") == 0 && argi + 1 < argc) {
          rdoEffort = atoi(argv[++argi]);
        }
        else if (strcmp(argv[argi], "-c") == 0 && argi + 1 < argc) {
          argi++;
          if (strcmp(argv[argi], "aaclc") == 0 || strcmp(argv[argi], "lc") == 0) {
            useSbrTool = 0;
          } else if (strcmp(argv[argi], "heaac") == 0 || strcmp(argv[argi], "he") == 0) {
            useSbrTool = 1;
          } else {
            fprintf(stderr, "Unknown codec mode: %s (use heaac/aaclc)\n", argv[argi]);
            return 1;
          }
          autoCodec = 0; /* User explicitly chose a codec */
        }
        else if (strcmp(argv[argi], "-m") == 0 && argi + 1 < argc) {
          argi++;
          if (strcmp(argv[argi], "mono") == 0 || strcmp(argv[argi], "m") == 0) {
            bEncodeMono = 1;
          } else if (strcmp(argv[argi], "stereo") == 0 || strcmp(argv[argi], "s") == 0) {
            bEncodeMono = 0;
          } else {
            fprintf(stderr, "Unknown channel mode: %s (use mono/stereo)\n", argv[argi]);
            return 1;
          }
        }
        else if (strcmp(argv[argi], "-f") == 0 && argi + 1 < argc) {
          argi++;
          if (strcmp(argv[argi], "adts") == 0) {
            outputFormat = OUTPUT_ADTS;
          }
          else if (strcmp(argv[argi], "mp4") == 0 || strcmp(argv[argi], "m4a") == 0) {
            outputFormat = OUTPUT_MP4;
          }
          else {
            fprintf(stderr, "Unknown format: %s\n", argv[argi]);
            return 1;
          }
        }
        else if (strcmp(argv[argi], "-w") == 0 && argi + 1 < argc) {
          bandwidth = (Word16)atoi(argv[++argi]);
        }
        else if (strcmp(argv[argi], "-t") == 0 && argi + 1 < argc) {
          tnsMode = atoi(argv[++argi]);
        }
        else if (strcmp(argv[argi], "-V") == 0 || strcmp(argv[argi], "--verbose") == 0) {
          verbose = 1;
        }
        else if (strcmp(argv[argi], "-P") == 0 || strcmp(argv[argi], "--pns-level") == 0) {
          if (argi + 1 < argc) {
            config.pnsLevel = atoi(argv[++argi]);
          }
        }
        else if (strcmp(argv[argi], "-q") == 0 && argi + 1 < argc) {
          qLevel = atoi(argv[++argi]);
          vbrMode = 1;
        }
        else if (strcmp(argv[argi], "-V") == 0 || strcmp(argv[argi], "--verbose") == 0) {
          verbose = 1;
        }
        else if (strcmp(argv[argi], "--no-is") == 0) {
          noIntensityStereo = 1;
        }
        else if (strcmp(argv[argi], "--no-ns") == 0) {
          errorDiffusion = 0;
        }
        else if (strcmp(argv[argi], "-h") == 0 || strcmp(argv[argi], "--help") == 0) {
          printUsage(argv[0]);
          return 0;
        }
        else {
          fprintf(stderr, "Unknown option: %s\n", argv[argi]);
          printUsage(argv[0]);
          return 1;
        }
      }
      else {
        /* positional arguments: input then output */
        if (!inputFileName) {
          inputFileName = argv[argi];
        } else if (!outputFileName) {
          outputFileName = argv[argi];
        } else {
          fprintf(stderr, "Too many arguments: %s\n", argv[argi]);
          printUsage(argv[0]);
          return 1;
        }
      }
    }
  }

  if (!inputFileName || !outputFileName) {
    printUsage(argv[0]);
    return 1;
  }

  fflush(stdout);
  
  /*
    open audio input file
  */

  inputInfo.bitsPerSample  = 16 ;       /* only relevant if valid == 1 */
  inputInfo.sampleRate     = 44100 ;    /* only relevant if valid == 1 */
  inputInfo.nChannels      = 2 ;        /* only relevant if valid == 1 */
  inputInfo.nSamples       = 0 ;        /* only relevant if valid == 1 */
  inputInfo.isLittleEndian = 1;

  inputInfo.fpScaleFactor  = 1.0 ;      /* must be set */
  inputInfo.valid          = 1 ;        /* must be set */
  inputInfo.useWaveExt     = 0;


  auError = AuChannelOpen (&inputFile, inputFileName, auFlags, &auType, &inputInfo);

  if(auError != AU_CHAN_OK){
    fprintf(stderr,"Error: could not open %s\n", inputFileName);
    exit(10);
  }

  if ( (!bEncodeMono) && (inputInfo.nChannels!=2) ) {
    /* Auto-detect: mono input → mono encoding */
    bEncodeMono = 1;
  }

#if (MAX_CHANNELS==1)
  if (!bEncodeMono) {
    fprintf(stderr,"Mono encoder cannot encode stereo coding mode !\n");
    exit(10);
  }

  if (inputInfo.nChannels!=1) {
    fprintf(stderr,"Mono encoder can only handle mono input files !\n");
    exit(10);
  }
#endif

  sampleRateAAC = inputInfo.sampleRate;

  nChannelsAAC = nChannelsSBR = bEncodeMono ? 1:inputInfo.nChannels;

  if (useSbrTool && inputInfo.sampleRate == 16000) {
    bDoUpsample = 1;
    inputInfo.sampleRate = 32000;
    bDingleRate = 1;
  }

  /* open encoder */
  /* make reasonable default settings */
  AacInitDefaultConfig(&config);
    
  if (tnsMode >= 0) {
    config.tnsMode = (Word16)tnsMode;
  }
  config.lambda = (Word32)(lambda * 65536.0f); /* Q16 */
  config.verbose = verbose;
  config.noIntensityStereo = noIntensityStereo;
  config.errorDiffusion = errorDiffusion;

  if (qLevel > 0) {
    /* Mapping Q-level to parameters (Low to Transparent) */
    struct {
      float lambda;
      Word32 br;
      Word16 bw;
      Word16 sbrQ;
    } qMap[] = {
      {15.0f, 24000, 10000, 15}, /* Q1: Very low */
      {10.0f, 32000, 12000, 30}, /* Q2 */
      {6.5f,  40000, 14000, 45}, /* Q3 */
      {4.5f,  48000, 15500, 60}, /* Q4: Std HE-AAC */
      {3.2f,  64000, 17000, 75}, /* Q5: Transition */
      {2.2f,  80000, 18500, 85}, /* Q6: Std AAC-LC */
      {1.5f,  96000, 20000, 95}, /* Q7 */
      {1.0f, 128000, 21000, 100},/* Q8: High */
      {0.7f, 160000, 22000, 100} /* Q9: Extreme */
    };
    int idx = qLevel - 1;
    if (idx < 0) idx = 0;
    if (idx > 8) idx = 8;
    
    lambda = qMap[idx].lambda;
    bitrate = qMap[idx].br * inputInfo.nChannels;
    if (bandwidth == 0) bandwidth = qMap[idx].bw;
    vbrQuality = qMap[idx].sbrQ;
    
    /* Decent heuristic: if Q is high, default to LC */
    if (qLevel >= 6 && autoCodec) {
        useSbrTool = 0;
    }
    
    /* If Q is very low, force HE-AAC if in auto mode */
    if (qLevel <= 4 && autoCodec) {
        useSbrTool = 1;
    }
  }

  nChannelsAAC = nChannelsSBR = bEncodeMono ? 1:inputInfo.nChannels;

  if ( useSbrTool && ( ((inputInfo.sampleRate == 48000) && (nChannelsAAC == 2) && (bitrate < 24000))
       || ((inputInfo.sampleRate == 48000) && (nChannelsAAC == 1) && (bitrate < 12000)) ) ) {
    bDo32Resample  = 1;
  }

  if (useSbrTool && inputInfo.sampleRate == 16000) {
    bDoUpsample = 1;
    inputInfo.sampleRate = 32000;
    bDingleRate = 1;
  }

  sampleRateAAC = inputInfo.sampleRate;

  if (useSbrTool && bDo32Resample) {
    sampleRateAAC = 32000;
  }

  config.bitRate = bitrate;
  config.nChannelsIn = nChannelsSBR;
  config.nChannelsOut = nChannelsAAC;
    
  config.bandWidth=bandwidth;
    
  if (!useSbrTool) {
    bDo32Resample = 0;
    bDoUpsample = 0;
    downsample = 0;
    writeOffset = 0;
    coreReadOffset = 0;
    coreWriteOffset = 0;
    envReadOffset = 0;
    envWriteOffset = 0;
    upsampleReadOffset = 0;
    if (bandwidth > 0) {
      config.bandWidth = bandwidth;
    } else {
      config.bandWidth = (Word16)limitCoreBandwidthByBitrate(inputInfo.sampleRate / 2, bitrate, nChannelsAAC, 0, 0);
    }
  }
  else if ( IsSbrSettingAvail(bitrate, nChannelsAAC, sampleRateAAC, (UWord32*)&sampleRateAAC) ) {
    sbrConfiguration sbrConfig;

    /* Determine if we are in dual-rate (downsample) or single-rate mode */
    if (sampleRateAAC < inputInfo.sampleRate) {
        bDingleRate = 0;
        downsample = 1;
    } else {
        bDingleRate = 1;
        downsample = 0;
    }
        
    InitializeSbrDefaults( &sbrConfig );
        
    sbrConfig.vbrMode = vbrMode;
    sbrConfig.vbrQuality = vbrQuality;
    sbrConfig.rdoEffort = rdoEffort;
    sbrConfig.autoMode = (Word16)autoCodec;

    AdjustSbrSettings( &sbrConfig,
                       bitrate,
                       nChannelsAAC,
                       sampleRateAAC,
                       AACENC_TRANS_FAC,
                       24000 );

    if (bandwidth > 0) {
      Word16 bestIdx = 0;
      Word32 minDiff = 0x7FFFFFFF;
      Word16 idx;
      
      for (idx = 0; idx < 16; idx++) {
        Word16 k0_min;
        Word16 k0;
        Word32 currentHz;
        Word32 diff;

        if (sampleRateAAC >= 44100) k0_min = 12;
        else if (sampleRateAAC >= 32000) k0_min = 16;
        else k0_min = 11;

        if (sampleRateAAC >= 44100) {
          Word16 v_offset[] = {-4, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 9, 11, 13, 16, 20};
          k0 = add(k0_min, v_offset[idx]);
        } else if (sampleRateAAC >= 32000) {
          Word16 v_offset[] = {-6, -4, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 9, 11, 13, 16};
          k0 = add(k0_min, v_offset[idx]);
        } else {
          Word16 v_offset[] = {0, 1, 2, 3, 4, 5, 6, 7, 9, 11, 13, 16, 20, 24, 28, 33};
          k0 = add(k0_min, v_offset[idx]);
        }

        currentHz = (Word32)k0 * sampleRateAAC / 32;
        diff = L_abs(L_sub(currentHz, (Word32)bandwidth));
        
        if (L_sub(diff, minDiff) < 0) {
          minDiff = diff;                                                   move32();
          bestIdx = idx;                                                    move16();
        }
      }
      sbrConfig.startFreq = bestIdx;                                        move16();
      sbrConfig.rdoEffort = -1; /* Disable dynamic RDO search to fix cutoff */ move16();
    }
        
    if (EnvOpen( &hEnvEnc,
             &sbrConfig,
             &config.bandWidth )) {
      fprintf(stderr, "EnvOpen failed!\n");
      exit(1);
    }
        
    /* set FIR resampler */
    if ( bDoUpsample ) {
      downsample = 0;
      InitResampler_firUp2( &(up2Sampler[0]), sampleRateAAC, sampleRateAAC * 2 );
#if (MAX_CHANNELS>1)
      InitResampler_firUp2( &(up2Sampler[1]), sampleRateAAC, sampleRateAAC * 2 );
#endif
      writeOffset        += AACENC_BLOCKSIZE * MAX_CHANNELS;
      coreReadOffset      = writeOffset;
      upsampleReadOffset  = writeOffset - (((INPUT_DELAY-up2Sampler[0].delay) >> 1) * MAX_CHANNELS);
      envWriteOffset      = ((INPUT_DELAY-up2Sampler[0].delay) &  0x1) * MAX_CHANNELS;
      envReadOffset       = 0;
    }
    else {
      if ( bDo32Resample ) {
        InitResampler_firDown32( &(up2Sampler[0]), &(down3Sampler[0]), sampleRateAAC * 3, sampleRateAAC * 2 );
#if (MAX_CHANNELS>1)
        InitResampler_firDown32( &(up2Sampler[1]), &(down3Sampler[1]), sampleRateAAC * 3, sampleRateAAC * 2 );
#endif
      }
      writeOffset = INPUT_DELAY * MAX_CHANNELS;
    }
  }
  else {
    fprintf(stderr,"IsSbrSettingAvail failed\n" );
    exit(1);
  }
    
  if ( downsample ) {
    /* transitionFac = (sampleRateAAC-config.bandWidth*2) * 1000 / sampleRateAAC; */
    InitResampler_firDown2( &(down2Sampler[0]), sampleRateAAC * 2, sampleRateAAC );
#if (MAX_CHANNELS>1)
    InitResampler_firDown2( &(down2Sampler[1]), sampleRateAAC * 2, sampleRateAAC );
#endif
      writeOffset += down2Sampler[0].delay * MAX_CHANNELS;
  }
    
  config.sampleRate = sampleRateAAC;

  error = AacEncOpen(&hAacEnc, config);
    
  if ( error ) {
    fprintf(stderr,"\nAacEncOpen failed %d\n", error );
    exit(1);
  }
  
  for ( i = 0; i < (Word32)sizeof(inputBuffer)/2; i++ ) {
    inputBuffer[i] = 0;
  }


  /*
    set up output file
  */
  if (outputFormat == OUTPUT_ADTS) {
    /* ADTS output: simple file write */
    adtsFile = fopen(outputFileName, "wb");
    if (!adtsFile) {
      fprintf(stderr, "Error: could not open output file %s\n", outputFileName);
      exit(10);
    }
  }
  else if (outputFormat == OUTPUT_MP4) {
    snprintf(tempAdtsFileName, sizeof(tempAdtsFileName), "%s.temp.aac", outputFileName);
    adtsFile = fopen(tempAdtsFileName, "wb");
    if (!adtsFile) {
      fprintf(stderr, "Error: could not open temp file %s\n", tempAdtsFileName);
      exit(10);
    }
  }

  /*
    LAME-style encoding info header
  */
  {
    const char *modeStr;
    Word32 outSampleRate = (useSbrTool && !bDingleRate) ? sampleRateAAC*2 : sampleRateAAC;
    
    if (nChannelsSBR == 2)
      modeStr = "Joint Stereo";
    else
      modeStr = "Mono";

    fprintf(stderr, "Encoding:\n");
    fprintf(stderr, "  %-20s %s\n", "Input:", inputFileName);
    fprintf(stderr, "  %-20s %ld Hz, %d ch, %d bit\n", "Input format:",
            (long)(bDoUpsample ? inputInfo.sampleRate/2 : inputInfo.sampleRate),
            inputInfo.nChannels, inputInfo.bitsPerSample);
    if (inputInfo.nSamples > 0) {
      char timeBuf[32];
      double totalSec = (double)inputInfo.nSamples / (bDoUpsample ? inputInfo.sampleRate/2 : inputInfo.sampleRate) / inputInfo.nChannels;
      formatTime(totalSec, timeBuf, sizeof(timeBuf));
      fprintf(stderr, "  %-20s %s\n", "Duration:", timeBuf);
    }
    fprintf(stderr, "-----------------------------------------------------\n");
    fprintf(stderr, "Encoding Settings:\n");
    fprintf(stderr, "  %-20s %s\n", "Input File:", inputFileName);
    fprintf(stderr, "  %-20s %s\n", "Output File:", outputFileName);
    fprintf(stderr, "  %-20s %s\n", "Codec:", useSbrTool ? "HE-AAC" : "AAC-LC");
    fprintf(stderr, "  %-20s %ld bps (%s)\n", "Bitrate:", (long)bitrate, vbrMode ? "VBR" : "ABR");
    fprintf(stderr, "  %-20s %ld Hz\n", "Sample Rate:", (long)outSampleRate);
    fprintf(stderr, "  %-20s %s\n", "Channels:", modeStr);
    fprintf(stderr, "  %-20s %s\n", "TNS:", (config.tnsMode > 0) ? "Enabled" : "Disabled");
    fprintf(stderr, "-----------------------------------------------------\n");
    fprintf(stderr, "\n");
  }
  

  startClock = clock();

  Init_WMOPS_counter();

#ifdef MEASURE_MAIN_AVERAGE
  cntId[SBR_ENC]        = getCounterId("SBR Encoder");
  cntId[RESAMPLER]      = getCounterId("Resampler");
  cntId[AAC_ENC]        = getCounterId("AAC Encoder");
#endif

#ifdef MEASURE_MAIN_WORST_CASE
  cntId[0]        = getCounterId("HE-AAC Encoder");
#endif
  /*
    set up input samples block size feed
  */
  inSamples = AACENC_BLOCKSIZE * inputInfo.nChannels * 2 ;

  if (bDo32Resample) {
    inSamples = (AACENC_BLOCKSIZE + AACENC_BLOCKSIZE / 2) * inputInfo.nChannels * 2;
  }
  else {
    if (bDoUpsample) {
      inSamples = AACENC_BLOCKSIZE * inputInfo.nChannels;
    }
    else {
      if (downsample) {
        inSamples = AACENC_BLOCKSIZE * inputInfo.nChannels * 2;
      } else {
        /* single-rate SBR: read 2048 samples per channel (SBR frame size) */
        inSamples = AACENC_BLOCKSIZE * inputInfo.nChannels * 2;
      }
    }
  }


  while ( 1 ) { /* encode loop */
    
#if defined(MEASURE_MAIN_AVERAGE) || defined(MEASURE_MAIN_WORST_CASE)
    /* initiate counter */
    setCounter(cntId[SBR_ENC]); 
    Reset_WMOPS_counter ();
#endif

    /* encode one frame */

    if (bDo32Resample) {
      Word16 outSamplesPerCh;
      Word16 idx = writeOffset;

      for (nRuns = 0; nRuns<2; nRuns++) {

        AuChannelReadShort(inputFile, resamplerScratch, inSamples/2, (int*)&numSamplesRead);
        
        if ( !numSamplesRead ) {
          fprintf( stderr, "\nend of %s reached\n", argv[2] );
          goto close_encoder;
        }
        
        /* downmix stereo input signal to mono */
        if ( inputInfo.nChannels == 2 && bEncodeMono) {
          for (i=0; i<numSamplesRead/2; i++)
            resamplerScratch[MAX_CHANNELS*i] = (resamplerScratch[2*i] + resamplerScratch[2*i+1])/2;
        }
        
        if ( config.nChannelsIn == 1 && inputInfo.nChannels == 1) {
          for(i=numSamplesRead-1;i>=0;i--) {
            resamplerScratch[MAX_CHANNELS*i] = resamplerScratch[i];
          }
          numSamplesRead *= 2;
        }
        
        /* 3:2 resampler */
        for ( ch = 0; ch < config.nChannelsIn; ch++ ) {
          Resample_firDown32( &(up2Sampler[ch]), 
                              &(down3Sampler[ch]), 
                              resamplerScratch+ch,
                              numSamplesRead/config.nChannelsIn,
                              config.nChannelsIn,
                              &inputBuffer[idx+ch],
                              &outSamplesPerCh,
                              config.nChannelsIn );
        }
        idx += outSamplesPerCh * config.nChannelsIn;
      }
      numSamplesRead = 2 * outSamplesPerCh * config.nChannelsIn;
    }
    else {

      AuChannelReadShort(inputFile, inputBuffer + writeOffset, inSamples, (int*)&numSamplesRead);
      
      if ( !numSamplesRead ) {
        fprintf( stderr, "\nend of %s reached\n", argv[2] );
        goto close_encoder;
      }

      /* downmix stereo input signal to mono */
      if ( inputInfo.nChannels == 2 && bEncodeMono) {
        for (i=0; i<numSamplesRead/2; i++)
          inputBuffer[writeOffset+i] = (inputBuffer[writeOffset+2*i] + inputBuffer[writeOffset+2*i+1])/2;
        numSamplesRead /= 2;
      }

#ifndef MONO_ONLY
      /* a stereo encoder always needs two channel input */
      if ( config.nChannelsIn == 1 && inputInfo.nChannels == 1) {
        /* Samples are already contiguous, no mapping needed */
      }
#endif
    }

    numEncSamples = 0;

    if (bDoUpsample) {
      for(ch=0;ch < inputInfo.nChannels;ch++) {
        Resample_firUp2( &(up2Sampler[ch]), 
                         inputBuffer+upsampleReadOffset+ch,
                         numSamplesRead/inputInfo.nChannels,
                         inputInfo.nChannels,
                         inputBuffer+envWriteOffset+ch,
                         &dummy,
                         inputInfo.nChannels );
      }
    }
    
    numAncDataBytes = 0;
    if (hEnvEnc) {
      EnvEncodeFrame( hEnvEnc,
                      inputBuffer+envReadOffset,
                      inputBuffer+coreWriteOffset,             /*!< Downmixed time samples (output) */
                      inputInfo.nChannels,
                      &numAncDataBytes,
                      ancDataBytes );

      /* Sync AAC core bandwidth with dynamically adjusted SBR crossover frequency */
      {
        Word32 xover = SbrGetXOverFreq(hEnvEnc);
        Word32 safeXover = limitCoreBandwidthByBitrate(xover, bitrate, nChannelsSBR, 1, autoCodec);
        AacEncUpdateBandwidth(hAacEnc, safeXover);
      }
    }

#ifdef MEASURE_MAIN_AVERAGE
    /* setup counters for resampler */
    fwc();
    setCounter(cntId[RESAMPLER]); 
    Reset_WMOPS_counter();
#endif
    if ( downsample ) {
      for ( ch = 0; ch < nChannelsAAC; ch++ ) {
        Word16 outSamples;
            
        Resample_firDown2( &(down2Sampler[ch]), 
                           inputBuffer+writeOffset+ch,
                           numSamplesRead/nChannelsAAC,
                           nChannelsAAC,
                           inputBuffer+ch,
                           &outSamples,
                           nChannelsAAC );
          
        numEncSamples += outSamples; 
      }
    } 
    else {
    }

    {
      Word16 numFramesToEncode = (!downsample && !bDoUpsample && !bDo32Resample) ? 2 : 1;
      Word16 fIdx;

      for (fIdx = 0; fIdx < numFramesToEncode; fIdx++) {
        if ((fIdx * AACENC_BLOCKSIZE * nChannelsAAC) >= (Word32)numSamplesRead) break;
        
        test();
        if (numSamplesRead < (fIdx + 1) * AACENC_BLOCKSIZE * nChannelsAAC) {
           /* partial frame at EOF, should technically be zero-padded but we'll stop for now */
           break;
        }

#ifdef MEASURE_MAIN_AVERAGE
        /* setup counters for AAC encoder */
        fwc();
        setCounter(cntId[AAC_ENC]); 
        Reset_WMOPS_counter();
#endif

        Word16 ancBytesThisFrame = (fIdx == 0) ? numAncDataBytes : 0;

        AacEncEncode( hAacEnc,
                      inputBuffer+coreReadOffset + fIdx*AACENC_BLOCKSIZE*nChannelsAAC,
                      (fIdx == 0) ? ancDataBytes : NULL,
                      &ancBytesThisFrame,
                      bitstreamOut,
                      nOutBytes );

        /*
          Write one frame of encoded audio to file
        */

        if (numOutBytes) {
          totalBytes += numOutBytes;
          if (outputFormat == OUTPUT_ADTS || outputFormat == OUTPUT_MP4) {
            /* Write ADTS header + raw frame */
            WriteAdtsHeader(adtsFile, 1 /* LC */, sampleRateAAC, nChannelsAAC, (int)numOutBytes);
            fwrite(bitstreamOut, 1, numOutBytes, adtsFile);
          }
        }
      }
    }

    if (bDoUpsample) {
      memmove( &inputBuffer[envReadOffset],
               &inputBuffer[envReadOffset+AACENC_BLOCKSIZE*inputInfo.nChannels*2],
               (envWriteOffset-envReadOffset)*sizeof(Word16));
      
      memmove( &inputBuffer[upsampleReadOffset],
               &inputBuffer[upsampleReadOffset+AACENC_BLOCKSIZE*inputInfo.nChannels],
               (writeOffset-upsampleReadOffset)*sizeof(Word16));
    }
    else {
      memmove( inputBuffer,inputBuffer+AACENC_BLOCKSIZE*2*inputInfo.nChannels,writeOffset*sizeof(Word16));
    }

    frmCnt++;

    /* LAME-style progress display */
    if ((frmCnt & 0xF) == 0 || !numSamplesRead) {
      Word16 numFramesToEncode = (!downsample && !bDoUpsample && !bDo32Resample) ? 2 : 1;
      double encodedSec = (double)frmCnt * 1024.0 * numFramesToEncode / (double)sampleRateAAC;
      double elapsed = (double)(clock() - startClock) / CLOCKS_PER_SEC;
      double speed = (elapsed > 0.01) ? encodedSec / elapsed : 0.0;
      double avgBitrate = (elapsed > 0.01) ? (double)totalBytes * 8.0 / encodedSec / 1000.0 : 0.0;
      char timeBuf[32];
      formatTime(encodedSec, timeBuf, sizeof(timeBuf));
      if (inputInfo.nSamples > 0) {
        double totalSec = (double)inputInfo.nSamples / (bDoUpsample ? inputInfo.sampleRate/2 : inputInfo.sampleRate) / inputInfo.nChannels;
        double progress = totalSec > 0.0 ? (encodedSec / totalSec) : 0.0;
        int barLength = 20;
        int maxLen;
        char bar[32];
        int j;
        if (progress > 1.0) progress = 1.0;
        maxLen = (int)(progress * barLength);
        for (j = 0; j < barLength; j++) {
          if (j < maxLen) bar[j] = '#';
          else bar[j] = '-';
        }
        bar[barLength] = '\0';
        fprintf(stderr, "\r  %s [%s] %3.0f%%  (%5.1fx)  %5.1f kbps   ", timeBuf, bar, progress * 100.0, speed, avgBitrate);
      } else {
        fprintf(stderr, "\r  %s  (%5.1fx)  %5.1f kbps   ", timeBuf, speed, avgBitrate);
      }
    }

    fwc();
#ifdef MEASURE_MAIN_WORST_CASE
    WMOPS_output(0);
#endif

  }


 close_encoder:

  /*
    Close encoder
  */

#ifdef MEASURE_MAIN_AVERAGE
  WMOPS_summary(0);
#endif

  fprintf( stderr,"\n" ); 
  fflush( stderr );

  AuChannelClose (inputFile);

  if (adtsFile) {
    fclose(adtsFile);
    adtsFile = NULL;
  }
  
  if (outputFormat == OUTPUT_MP4) {
    int ext_sr = (useSbrTool && !bDingleRate) ? sampleRateAAC*2 : sampleRateAAC;
    int err = convert_adts_to_m4a(tempAdtsFileName, outputFileName, ext_sr, sampleRateAAC, nChannelsAAC);
    if (err) {
      fprintf(stderr, "\nWriting of MP4 file failed (err=%d)\n", err);
    }
    remove(tempAdtsFileName);
  }

  /* LAME-style final summary */
  {
    Word16 numFramesToEncode = (!downsample && !bDoUpsample && !bDo32Resample) ? 2 : 1;
    double encodedSec = (double)frmCnt * 1024.0 * numFramesToEncode / (double)sampleRateAAC;
    double elapsed = (double)(clock() - startClock) / CLOCKS_PER_SEC;
    double speed = (elapsed > 0.01) ? encodedSec / elapsed : 0.0;
    double avgBitrate = (encodedSec > 0.01) ? (double)totalBytes * 8.0 / encodedSec / 1000.0 : 0.0;
    char durBuf[32], elBuf[32];
    formatTime(encodedSec, durBuf, sizeof(durBuf));
    formatTime(elapsed, elBuf, sizeof(elBuf));

    fprintf(stderr, "\r                                             \n");
    fprintf(stderr, "Encoding finished.\n");
    fprintf(stderr, "  %-20s %s\n", "Duration:", durBuf);
    fprintf(stderr, "  %-20s %s  (%.1fx)\n", "Encoding time:", elBuf, speed);
    fprintf(stderr, "  %-20s %.1f kbps\n", "Average bitrate:", avgBitrate);
    fprintf(stderr, "  %-20s %ld bytes\n", "File size:", (long)totalBytes);
  }

  return 0;
}

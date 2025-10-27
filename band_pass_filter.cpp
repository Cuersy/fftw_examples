///////
// 
// BAND PASS FILTER WITH FFTW AND SNDFILE
// 
//////



#include<iostream>
#include<math.h>
#include<cmath>
#include<stdlib.h>
#include <fftw3.h>
#include<sndfile.h>
#include<stdio.h>
using namespace std;
#ifndef M_PI
    constexpr double PI = 3.14159265358979323846;
#else
    constexpr double PI = M_PI;
#endif
#define ondebug false

#define noise_threshold 0.02


#define human_voice_low 300.0
#define human_voice_high 2400.0

#define noise_reduction_low 2400.0
#define noise_reduction_high 8000.0

int main() {
	SNDFILE* infile, * outfile;
	SF_INFO sfinfo;
	infile = sf_open("/home/urname/samplewavs/input.wav", SFM_READ, &sfinfo);
	if (!infile) {
		cout << "There's no file named input.wav" << endl;
		return -1;
	}

	int num_frames = sfinfo.frames;
	int num_channels = sfinfo.channels;
	int N = num_frames;
  // allocating memory thingss
	double* in_interleaved = (double*)malloc(sizeof(double) * num_frames * num_channels);
	double* out_interleaved = (double*)malloc(sizeof(double) * num_frames * num_channels);

	sf_readf_double(infile, in_interleaved, num_frames);
	sf_close(infile);
	double max_hz = 0.0;
	if (ondebug) {
		cout << "Sample Rate: " << sfinfo.samplerate << " Hz" << endl;
		cout << "Channels: " << num_channels << endl;
		cout << "Frames: " << num_frames << endl;
		cout << "\n=== SPEKTRUM ANALYSIS ===" << endl;
	}
	for (int ch = 0; ch < num_channels; ch++) {
		double* in = (double*)fftw_malloc(sizeof(double) * N);
		double* out = (double*)fftw_malloc(sizeof(double) * N);
		fftw_complex* freq = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * (N / 2 + 1));

		for (int i = 0; i < N; i++) {
			in[i] = in_interleaved[i * num_channels + ch];
		}

		fftw_plan plan_forward = fftw_plan_dft_r2c_1d(N, in, freq, FFTW_ESTIMATE);
		fftw_execute(plan_forward);

		if (ondebug) cout << "\nChannel " << (ch + 1) << " Spectrum (Before Filter):" << endl;
		if (ondebug) cout << "Freq (Hz)\tMagnitude (dB)" << endl;
		if (ondebug) {
			for (int i = 0; i < 50; i++) {
				double freq_hz = (double)i * sfinfo.samplerate / N;
				double magnitude = sqrt(freq[i][0] * freq[i][0] + freq[i][1] * freq[i][1]);
				double magnitude_db = 20.0 * log10(magnitude + 1e-10);
				if (i % 5 == 0) {
					printf("%.2f Hz\t\t%.2f dB\n", freq_hz, magnitude_db);
				}
			}
		}
		for (int i = 0; i < N / 2 + 1; i++) {
			double freq_in_hz = (double)i * sfinfo.samplerate / N;
			max_hz = max(max_hz, freq_in_hz);
			if (freq_in_hz < human_voice_low && freq_in_hz > 0.0) {
				// low hz bastirma (gurultu prediction)
				freq[i][0] = 0.0;
				freq[i][1] = 0.0;
			}
			else if (freq_in_hz > human_voice_low && freq_in_hz < human_voice_high) {
				// kullanici ses guclendirme (Kullanicinin sesleri 300 > x > 2400 hz olarak berlirleniyo)
				freq[i][0] *= 1.5;
				freq[i][1] *= 1.5;
			}
			else if (freq_in_hz > noise_reduction_low && freq_in_hz < noise_reduction_high) {
				// yuksek hz kisma (parazit azaltma)
				freq[i][0] -= freq[i][0] * 0.3;
				freq[i][1] -= freq[i][1] * 0.3;
			}
		}

		if (ondebug) cout << "\nChannel " << (ch + 1) << " Spectrum (after filter):" << endl;
		if (ondebug) cout << "Freq (Hz)\tMagnitude (dB)" << endl;
		if (ondebug) {
			for (int i = 1200; i < 1300; i++) {
				double freq_hz = (double)i * sfinfo.samplerate / N;
				double magnitude = sqrt(freq[i][0] * freq[i][0] + freq[i][1] * freq[i][1]);
				double magnitude_db = 20.0 * log10(magnitude + 1e-10);
				if (i % 5 == 0) {
					printf("%.2f Hz\t\t%.2f dB\n", freq_hz, magnitude_db);
				}
			}
		}
		fftw_plan plan_backward = fftw_plan_dft_c2r_1d(N, freq, out, FFTW_ESTIMATE);
		fftw_execute(plan_backward);

		for (int i = 0; i < N; i++) {
			out_interleaved[i * num_channels + ch] = out[i] / N;
		}

		fftw_destroy_plan(plan_forward);
		fftw_destroy_plan(plan_backward);
		fftw_free(in);
		fftw_free(out);
		fftw_free(freq);
	}

	SF_INFO sfoutinfo = sfinfo;
	sfoutinfo.format = SF_FORMAT_WAV | SF_FORMAT_PCM_16;
	outfile = sf_open("output.wav", SFM_WRITE, &sfoutinfo);
	if (!outfile) {
		printf("Output fail: %s\n", sf_strerror(NULL));
		return 1;
	}
	sf_writef_double(outfile, out_interleaved, num_frames);
	sf_close(outfile);

	free(in_interleaved);
	free(out_interleaved);
	if (ondebug) cout << "\nMax Hertz : " << max_hz << " Hz" << endl;

	cout << "\nOK" << endl;

	return 0;
}

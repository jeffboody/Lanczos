/*
 * Copyright (c) 2026 Jeff Boody
 *
 * Permission is hereby granted, free of charge, to any person obtaining a
 * copy of this software and associated documentation files (the "Software"),
 * to deal in the Software without restriction, including without limitation
 * the rights to use, copy, modify, merge, publish, distribute, sublicense,
 * and/or sell copies of the Software, and to permit persons to whom the
 * Software is furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included
 * in all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 *
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define LOG_TAG "lanczos"
#include "libcc/cc_log.h"
#include "libcc/cc_memory.h"
#include "liblanczos/lanczos_resampler.h"
#include "texgz/texgz_png.h"
#include "texgz/texgz_tex.h"

/***********************************************************
* public                                                   *
***********************************************************/

int main(int argc, const char** argv)
{
	if(argc != 1)
	{
		LOGE("usage: %s", argv[0]);
		return EXIT_FAILURE;
	}

	lanczos_resampler_t resampler = { 0 };

	lanczos_param_t param =
	{
		.a          = 3,
		.edge_mode  = LANCZOS_EDGE_MODE_CLAMP,
		.clamp_mode = LANCZOS_CLAMP_MODE_ENABLE,
		.clamp_min  = 0.0f,
		.clamp_max  = 1.0f,
	};

	texgz_tex_t* tex1 = texgz_png_import("tomato-2k.png");
	if(tex1 == NULL)
	{
		return EXIT_FAILURE;
	}

	if(texgz_tex_convertF(tex1, 0.0f, 1.0f, TEXGZ_FLOAT,
	                      TEXGZ_RGBA) == 0)
	{
		goto fail_convertF;
	}

	// s1 is a reference to tex1
	lanczos_signal_t s1 =
	{
		.channels = 4,
		.width    = tex1->width,
		.height   = tex1->height,
		.depth    = 1,
		.data     = (float*) tex1->pixels,
	};

	lanczos_signal_t* s2;
	s2 = lanczos_signal_new(4, 256, 256, 1);
	if(s2 == NULL)
	{
		goto fail_s2;
	}

	// resample data
	if(lanczos_resampler_apply(&resampler, &param, &s1, s2) == 0)
	{
		goto fail_resample;
	}

	texgz_tex_t* tex2;
	tex2 = texgz_tex_new(256, 256, 256, 256,
                         TEXGZ_FLOAT, TEXGZ_RGBA,
                         (unsigned char*) s2->data);
	if(tex2 == NULL)
	{
		goto fail_tex2;
	}

	if(texgz_tex_convertF(tex2, 0.0f, 1.0f,
	                      TEXGZ_UNSIGNED_BYTE,
	                      TEXGZ_RGBA) == 0)
	{
		goto fail_convert;
	}

	if(texgz_png_export(tex2, "tomato-256-lanczos.png") == 0)
	{
		goto fail_export;
	}

	texgz_tex_delete(&tex2);
	lanczos_signal_delete(&s2);
	lanczos_resampler_discard(&resampler);
	texgz_tex_delete(&tex1);

	// success
	return EXIT_SUCCESS;

	// failure
	fail_export:
	fail_convert:
		texgz_tex_delete(&tex2);
	fail_tex2:
	fail_resample:
		lanczos_signal_delete(&s2);
	fail_s2:
		lanczos_resampler_discard(&resampler);
	fail_convertF:
		texgz_tex_delete(&tex1);
	return EXIT_FAILURE;
}

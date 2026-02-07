shader_type spatial;

#include "res://fluorescent_utils.gdshaderinc"
#include "res://matrix_utils.gdshaderinc"

// Implements the fluorescence rendering model from:
//  Laurent Belcour, Alban Fichet, Pascal Barla.
//  "A Fluorescent Material Model for Non-Spectral Editing & Rendering"
//  SIGGRAPH 2025. hal-05267431
//
// All matrices are stored as row-major float arrays instead of native "mat"
// types. This is for consistency, since the model requires 5x5, 4x5, 5x4, 4x3 and 3x4
// matrices that have no native GDShader equivalent.


// Base albedo texture
uniform sampler2D albedo : source_color;

// Absorption peak wavelength in nm
uniform float mean_absorption : hint_range(300.0, 750.0, 1.0);

// Absorption bandwidth in nm (how spectrally broad the absorption is)
uniform float sigma_absorption : hint_range(1.0, 400.0, 1.0);

uniform float mu_e_min : hint_range(400.0, 700.0) = 500.0;
uniform float mu_e_max : hint_range(400.0, 700.0) = 650.0;
uniform float sigma_e_min : hint_range(5.0, 200.0) = 20.0;
uniform float sigma_e_max : hint_range(5.0, 200.0) = 80.0;
uniform float intensity_max : hint_range(0.0, 10.0) = 1.0;



// CIE XYZ + UV Gaussian fit parameters for sensitivity functions (Table 1).
// 5 Gaussians: 2 for X (bimodal), 1 for Y, 1 for Z, 1 for U.
const float BASIS_AMPLITUDES[5] = float[5](
	0.35087,   1.141263,  1.024335,  1.915863,  1.0
);
const float BASIS_MEANS[5] = float[5](
	443.412226, 596.813847, 560.186336, 447.268188, 382.535501
);
const float BASIS_SIGMAS[5] = float[5](
	20.838149, 33.276659, 43.8981132, 23.542626, 57.432550
);

// Grouping matrix TG (5x4): maps 5 basis Gaussians to 4 XYZU channels (Eq. 29).
const float TG[20] = float[20](
	1.0, 0.0, 0.0, 0.0,
	1.0, 0.0, 0.0, 0.0,
	0.0, 1.0, 0.0, 0.0,
	0.0, 0.0, 1.0, 0.0,
	0.0, 0.0, 0.0, 1.0
);

// Transpose of TG (4x5)
const float TG_T[20] = float[20](
	1.0, 1.0, 0.0, 0.0, 0.0,
	0.0, 0.0, 1.0, 0.0, 0.0,
	0.0, 0.0, 0.0, 1.0, 0.0,
	0.0, 0.0, 0.0, 0.0, 1.0
);

// Correction matrix C (4x4)
// Precomputed from Table 1 parameters.
const float C[16] = float[16](
	 0.03316111, -0.02496005, -0.00439359,  0.00015203,
	-0.02496005,  0.03107415,  0.00273597, -0.00029312,
	-0.00439359,  0.00273597,  0.00909304, -0.00523416,
	 0.00015203, -0.00029312, -0.00523416,  0.01311581
);

// XYZ -> XYZU extension matrix TU (4x3): adds the U channel (Eq. 31).
const float TU[12] = float[12](
	 1.0,       0.0,       0.0,
	 0.0,       1.0,       0.0,
	 0.0,       0.0,       1.0,
	-0.0145415, 0.0267372, 0.397627
);

// XYZU -> XYZ truncation matrix T (3x4): drops the U channel (Eq. 30).
const float T[12] = float[12](
	1.0, 0.0, 0.0, 0.0,
	0.0, 1.0, 0.0, 0.0,
	0.0, 0.0, 1.0, 0.0
);

// sRGB <-> CIE XYZ conversion matrices (D65 illuminant).
// Source: http://www.brucelindbloom.com/index.html?Eqn_RGB_XYZ_Matrix.html
const float SRGB_TO_XYZ[9] = float[9](
	0.4124564, 0.3575761, 0.1804375,
	0.2126729, 0.7151522, 0.0721750,
	0.0193339, 0.1191920, 0.9503041
);

const float XYZ_TO_SRGB[9] = float[9](
	 3.2404542, -1.5371385, -0.4985314,
	-0.9692660,  1.8760108,  0.0415560,
	 0.0556434, -0.2040259,  1.0572252
);

// Transposed F_bar matrix (4x4), computed once per vertex and interpolated.
// The transpose is needed because Eq. 13 defines F_bar with rows = input channels,
// but Eq. 10 needs rows = output channels for the matrix-vector product.
varying float F_bar_transposed[16];


void vertex() {}

void fragment() {
	vec3 hsv = rgb_to_hsv(texture(albedo, UV).rgb);
	float mean_emission  = mix(mu_e_min, mu_e_max, hsv.x);
	float sigma_emission = mix(sigma_e_min, sigma_e_max, hsv.y);
	float intensity      = hsv.z * intensity_max;
	// Eq. 32-33
	float alpha = intensity * calculate_alpha_max(mean_emission, sigma_emission);

	// Build the 5x5 intermediate matrix F_circle (Eq. 28)
	float F_circle[25];

	for (int j = 0; j < 5; j++) {
		for (int k = 0; k < 5; k++) {
			// Eq. 18
			float alpha_jk = calculate_alpha_jk(
				alpha,
				BASIS_AMPLITUDES[j], 
				BASIS_AMPLITUDES[k],
				mean_absorption,
				mean_emission,
				BASIS_MEANS[j],
				BASIS_MEANS[k],
				sigma_absorption,
				sigma_emission,
				BASIS_SIGMAS[j],
				BASIS_SIGMAS[k]
			);

			float mu_j    = gaussian_product_mean(mean_absorption, sigma_absorption, BASIS_MEANS[j],  BASIS_SIGMAS[j]);
			float sigma_j = gaussian_product_sigma(sigma_absorption, BASIS_SIGMAS[j]);

			float mu_k    = gaussian_product_mean(mean_emission, sigma_emission, BASIS_MEANS[k], BASIS_SIGMAS[k]);
			float sigma_k = gaussian_product_sigma(sigma_emission, BASIS_SIGMAS[k]);

			// Eq. 28
			F_circle[j * 5 + k] = calculate_f_circle_jk(
				alpha_jk,
				sigma_j,
				sigma_k,
				mu_j,
				mu_k
			);
		}
	}

	// Eq. 15
	
	// TG^T (4×5) x F_circle (5×5) -> (4×5)
	float temp_4x5[20];
	mat4x5_mul_mat5x5(TG_T, F_circle, temp_4x5);

	// (4×5) x TG (5×4) -> (4×4)
	float temp_4x4[16];
	mat4x5_mul_mat5x4(temp_4x5, TG, temp_4x4);

	// (4×4) x C (4×4) -> F_bar (4×4)
	float F_bar[16];
	mat4x4_mul_mat4x4(temp_4x4, C, F_bar);

	float F_bar_T[16];
	mat4x4_transpose(F_bar, F_bar_T);
	F_bar_transposed = F_bar_T;
}

void light() {
	// Convert albedo from linear sRGB -> XYZ -> XYZU
	vec3 albedo_linear = texture(albedo, UV).rgb;
	vec3 albedo_xyz = mat3x3_mul_vec3(SRGB_TO_XYZ, albedo_linear);
	vec4 albedo_xyzu = mat4x3_mul_vec3(TU, albedo_xyz);

	// Convert incident light from linear sRGB -> XYZ -> XYZU
	vec3 light_xyz = mat3x3_mul_vec3(SRGB_TO_XYZ, LIGHT_COLOR);
	vec4 light_xyzu = mat4x3_mul_vec3(TU, light_xyz);

	// Simplified model: assumes no spectral cross-coupling in reflectance.
	float R[16];
	mat4x4_diagonal(albedo_xyzu, R);

	float I[16];
	mat4x4_identity(I);

	float I_minus_R[16];
	mat4x4_sub(I, R, I_minus_R);

	// Eq. 10
	vec4 transmitted = mat4x4_mul_vec4(I_minus_R, light_xyzu);
	vec4 fluorescence = mat4x4_mul_vec4(F_bar_transposed, transmitted);
	vec4 reflection = albedo_xyzu * light_xyzu;
	vec4 outgoing_xyzu = reflection + fluorescence;

	// Convert result from XYZU -> XYZ -> linear sRGB
	vec3 outgoing_xyz = outgoing_xyzu.xyz;
	vec3 outgoing_srgb = mat3x3_mul_vec3(XYZ_TO_SRGB, outgoing_xyz);

	// Apply Lambertian shading
	float NdotL = max(dot(NORMAL, LIGHT), 0.0);
	DIFFUSE_LIGHT += outgoing_srgb * ATTENUATION * NdotL;
}

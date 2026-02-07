// All matrices are stored as flat float arrays in ROW-MAJOR order.
// For a matrix of size R×C, element at row i, column j is at index [i*C + j].

// 3x3 matrix x vec3 -> vec3
vec3 mat3x3_mul_vec3(float m[9], vec3 v) {
	return vec3(
		m[0] * v.x + m[1] * v.y + m[2] * v.z,
		m[3] * v.x + m[4] * v.y + m[5] * v.z,
		m[6] * v.x + m[7] * v.y + m[8] * v.z
	);
}

// 4x4 matrix x vec4 -> vec4
vec4 mat4x4_mul_vec4(float m[16], vec4 v) {
	return vec4(
		m[0]  * v.x + m[1]  * v.y + m[2]  * v.z + m[3]  * v.w,
		m[4]  * v.x + m[5]  * v.y + m[6]  * v.z + m[7]  * v.w,
		m[8]  * v.x + m[9]  * v.y + m[10] * v.z + m[11] * v.w,
		m[12] * v.x + m[13] * v.y + m[14] * v.z + m[15] * v.w
	);
}

// 4x3 matrix x vec3 -> vec4
vec4 mat4x3_mul_vec3(float m[12], vec3 v) {
	return vec4(
		m[0] * v.x + m[1]  * v.y + m[2]  * v.z,
		m[3] * v.x + m[4]  * v.y + m[5]  * v.z,
		m[6] * v.x + m[7]  * v.y + m[8]  * v.z,
		m[9] * v.x + m[10] * v.y + m[11] * v.z
	);
}

// 4x4 x 4x4 -> 4×4
void mat4x4_mul_mat4x4(float a[16], float b[16], out float result[16]) {
	for (int i = 0; i < 4; i++) {
		for (int j = 0; j < 4; j++) {
			float sum = 0.0;
			for (int k = 0; k < 4; k++) {
				sum += a[i * 4 + k] * b[k * 4 + j];
			}
			result[i * 4 + j] = sum;
		}
	}
}

// 4x5 x 5x5 -> 4x5
void mat4x5_mul_mat5x5(float a[20], float b[25], out float result[20]) {
	for (int i = 0; i < 4; i++) {
		for (int j = 0; j < 5; j++) {
			float sum = 0.0;
			for (int k = 0; k < 5; k++) {
				sum += a[i * 5 + k] * b[k * 5 + j];
			}
			result[i * 5 + j] = sum;
		}
	}
}

// 4x5 x 5x4 -> 4x4
void mat4x5_mul_mat5x4(float a[20], float b[20], out float result[16]) {
	for (int i = 0; i < 4; i++) {
		for (int j = 0; j < 4; j++) {
			float sum = 0.0;
			for (int k = 0; k < 5; k++) {
				sum += a[i * 5 + k] * b[k * 4 + j];
			}
			result[i * 4 + j] = sum;
		}
	}
}


// 4x4 element-wise subtraction
void mat4x4_sub(float a[16], float b[16], out float result[16]) {
	for (int i = 0; i < 16; i++) {
		result[i] = a[i] - b[i];
	}
}


// 4x4 transpose
void mat4x4_transpose(float m[16], out float result[16]) {
	for (int i = 0; i < 4; i++) {
		for (int j = 0; j < 4; j++) {
			result[j * 4 + i] = m[i * 4 + j];
		}
	}
}

// Build a 4x4 identity matrix
void mat4x4_identity(out float result[16]) {
	for (int i = 0; i < 16; i++) {
		result[i] = 0.0;
	}
	result[0]  = 1.0;
	result[5]  = 1.0;
	result[10] = 1.0;
	result[15] = 1.0;
}

// Build a 4x4 diagonal matrix from a vec4
void mat4x4_diagonal(vec4 d, out float result[16]) {
	for (int i = 0; i < 16; i++) {
		result[i] = 0.0;
	}
	result[0]  = d.x;
	result[5]  = d.y;
	result[10] = d.z;
	result[15] = d.w;
}

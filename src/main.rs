use std::io::{self, Write};

fn main() {
    print!("Enter the text to encode: ");
    io::stdout().flush().unwrap();

    let mut input = String::new();
    io::stdin()
        .read_line(&mut input)
        .expect("Failed to read line");
    let input = input.trim();

    if input.is_empty() {
        eprintln!("Error: Input cannot be empty.");
        return;
    }

    const MAX_BYTES: usize = 16;
    if input.len() > MAX_BYTES {
        eprintln!(
            "Error: Input is too long for a Version 1 QR Code (max {} bytes).",
            MAX_BYTES
        );
        return;
    }

    println!("\nGenerating QR Code for: \"{}\"", input);

    let data_codewords = encoder::encode_data(input);

    let ec_codewords = reed_solomon::generate_ec_codewords(&data_codewords, 10);

    let final_codewords = matrix::interleave_codewords(&data_codewords, &ec_codewords);

    let final_matrix = matrix::build_matrix(&final_codewords);

    print_qr_matrix(&final_matrix);
}

fn print_qr_matrix(matrix: &matrix::Matrix) {
    let quiet_zone = 2;
    for _ in 0..quiet_zone {
        println!();
    }
    for y in 0..matrix.size {
        print!("{}", " ".repeat(quiet_zone * 2));
        for x in 0..matrix.size {
            print!("{}", if matrix.get(x, y) { "██" } else { "  " });
        }
        println!();
    }
    for _ in 0..quiet_zone {
        println!();
    }
}

mod encoder {

    pub fn encode_data(input: &str) -> Vec<u8> {
        let mut bits = Bitstream::new();

        bits.push(4, 4);

        bits.push(input.len() as u32, 8);

        for byte in input.bytes() {
            bits.push(byte as u32, 8);
        }

        let terminator_bits = std::cmp::min(4, 208 - bits.len());
        bits.push(0, terminator_bits);

        while bits.len() % 8 != 0 {
            bits.push_bit(false);
        }

        let required_data_bytes = 16;
        while bits.len() / 8 < required_data_bytes {
            bits.push(0b11101100, 8);
            if bits.len() / 8 < required_data_bytes {
                bits.push(0b00010001, 8);
            }
        }

        bits.to_bytes()
    }

    struct Bitstream {
        bits: Vec<bool>,
    }

    impl Bitstream {
        fn new() -> Self {
            Self { bits: Vec::new() }
        }

        fn push(&mut self, val: u32, n_bits: usize) {
            for i in (0..n_bits).rev() {
                self.bits.push((val >> i) & 1 == 1);
            }
        }

        fn push_bit(&mut self, bit: bool) {
            self.bits.push(bit);
        }

        fn len(&self) -> usize {
            self.bits.len()
        }

        fn to_bytes(&self) -> Vec<u8> {
            self.bits
                .chunks(8)
                .map(|chunk| chunk.iter().fold(0, |acc, &bit| (acc << 1) | (bit as u8)))
                .collect()
        }
    }
}

mod galois_field {
    const LOG_TABLE: [u8; 256] = [
        0, 0, 1, 25, 2, 50, 26, 198, 3, 223, 51, 238, 27, 104, 199, 75, 4, 100, 224, 14, 52, 141,
        239, 129, 28, 193, 105, 248, 200, 8, 76, 113, 5, 138, 101, 47, 225, 36, 15, 33, 53, 147,
        142, 218, 240, 18, 130, 69, 29, 181, 194, 125, 106, 39, 249, 185, 201, 154, 9, 120, 77,
        228, 114, 166, 6, 191, 139, 98, 102, 221, 48, 253, 226, 152, 37, 179, 16, 145, 34, 136, 54,
        208, 148, 206, 143, 150, 219, 189, 241, 210, 19, 92, 131, 56, 70, 64, 30, 66, 182, 163,
        195, 72, 126, 110, 107, 58, 40, 84, 250, 133, 186, 61, 202, 94, 155, 159, 10, 21, 121, 43,
        78, 212, 229, 172, 115, 243, 167, 87, 7, 112, 192, 247, 140, 128, 99, 13, 103, 74, 222,
        237, 49, 197, 254, 24, 227, 165, 153, 119, 38, 184, 180, 124, 17, 68, 146, 217, 35, 32,
        137, 46, 55, 63, 209, 91, 149, 188, 207, 205, 144, 135, 151, 178, 220, 252, 190, 97, 242,
        86, 211, 171, 20, 42, 93, 158, 132, 60, 57, 83, 71, 109, 65, 162, 31, 45, 67, 216, 183,
        123, 164, 118, 196, 23, 73, 236, 127, 12, 111, 246, 108, 161, 59, 82, 41, 157, 85, 170,
        251, 96, 134, 177, 187, 204, 62, 90, 203, 89, 95, 176, 156, 169, 160, 81, 11, 245, 22, 235,
        122, 117, 44, 215, 79, 174, 213, 233, 230, 231, 173, 232, 116, 214, 244, 234, 168, 80, 88,
        175,
    ];

    pub fn exp(i: usize) -> u8 {
        let mut val: u8 = 1;
        for _ in 0..i {
            let shifted = val << 1;
            val = if (val & 0x80) != 0 {
                shifted ^ 0x1d_u8
            } else {
                shifted
            };
        }
        val
    }

    pub fn multiply(a: u8, b: u8) -> u8 {
        if a == 0 || b == 0 {
            0
        } else {
            let log_a = LOG_TABLE[a as usize] as u16;
            let log_b = LOG_TABLE[b as usize] as u16;
            exp(((log_a + log_b) % 255) as usize)
        }
    }

    pub fn poly_div(dividend: &[u8], divisor: &[u8]) -> Vec<u8> {
        let mut result = dividend.to_vec();
        for i in 0..(dividend.len() - divisor.len() + 1) {
            let coef = result[i];
            if coef != 0 {
                for j in 1..divisor.len() {
                    result[i + j] ^= multiply(divisor[j], coef);
                }
            }
        }
        result.split_off(dividend.len() - divisor.len() + 1)
    }
}

mod reed_solomon {
    use super::galois_field;

    pub fn generate_ec_codewords(data_codewords: &[u8], num_ec_codewords: usize) -> Vec<u8> {
        let generator = get_generator_poly(num_ec_codewords);
        let mut message_poly = data_codewords.to_vec();
        message_poly.resize(data_codewords.len() + num_ec_codewords, 0);
        galois_field::poly_div(&message_poly, &generator)
    }

    fn get_generator_poly(degree: usize) -> Vec<u8> {
        let mut last_poly = vec![1];
        for i in 0..degree {
            let current_poly = vec![1, galois_field::exp(i)];
            last_poly = poly_mul(&last_poly, &current_poly);
        }
        last_poly
    }

    fn poly_mul(p1: &[u8], p2: &[u8]) -> Vec<u8> {
        let mut result = vec![0; p1.len() + p2.len() - 1];
        for i in 0..p1.len() {
            for j in 0..p2.len() {
                result[i + j] ^= galois_field::multiply(p1[i], p2[j]);
            }
        }
        result
    }
}

mod matrix {
    const SIZE: usize = 21;

    pub type Matrix = super::matrix::QrMatrix;

    pub struct QrMatrix {
        pub size: usize,
        grid: Vec<bool>,
        is_reserved: Vec<bool>,
    }

    impl QrMatrix {
        pub fn new() -> Self {
            Self {
                size: SIZE,
                grid: vec![false; SIZE * SIZE],
                is_reserved: vec![false; SIZE * SIZE],
            }
        }

        pub fn get(&self, x: usize, y: usize) -> bool {
            self.grid[y * self.size + x]
        }

        pub fn set(&mut self, x: usize, y: usize, value: bool, reserved: bool) {
            self.grid[y * self.size + x] = value;
            if reserved {
                self.is_reserved[y * self.size + x] = true;
            }
        }

        pub fn is_reserved(&self, x: usize, y: usize) -> bool {
            self.is_reserved[y * self.size + x]
        }

        pub fn apply_mask(&self, mask_pattern: u8) -> Self {
            let mut masked = self.clone();
            for y in 0..self.size {
                for x in 0..self.size {
                    if !self.is_reserved(x, y) {
                        let mask_cond = match mask_pattern {
                            0 => (x + y) % 2 == 0,
                            1 => y % 2 == 0,
                            2 => x % 3 == 0,
                            3 => (x + y) % 3 == 0,
                            4 => (y / 2 + x / 3) % 2 == 0,
                            5 => (x * y) % 2 + (x * y) % 3 == 0,
                            6 => ((x * y) % 2 + (x * y) % 3) % 2 == 0,
                            7 => ((x + y) % 2 + (x * y) % 3) % 2 == 0,
                            _ => false,
                        };
                        if mask_cond {
                            masked.grid[y * self.size + x] ^= true;
                        }
                    }
                }
            }
            masked
        }
    }

    impl Clone for QrMatrix {
        fn clone(&self) -> Self {
            QrMatrix {
                size: self.size,
                grid: self.grid.clone(),
                is_reserved: self.is_reserved.clone(),
            }
        }
    }

    pub fn build_matrix(codewords: &[u8]) -> Matrix {
        let mut matrix = Matrix::new();
        draw_function_patterns(&mut matrix);
        place_data(&mut matrix, codewords);

        let (best_mask_pattern, best_masked_matrix) = find_best_mask(&matrix);

        let mut final_matrix = best_masked_matrix;
        draw_format_string(&mut final_matrix, best_mask_pattern);

        final_matrix
    }

    fn draw_function_patterns(matrix: &mut Matrix) {
        draw_finder_pattern(matrix, 0, 0);
        draw_finder_pattern(matrix, SIZE - 7, 0);
        draw_finder_pattern(matrix, 0, SIZE - 7);

        for i in 8..(SIZE - 8) {
            let value = i % 2 == 0;
            matrix.set(i, 6, value, true);
            matrix.set(6, i, value, true);
        }

        matrix.set(8, SIZE - 8, true, true);
    }

    fn draw_finder_pattern(matrix: &mut Matrix, x_start: usize, y_start: usize) {
        for y in 0..7 {
            for x in 0..7 {
                let is_black = (x == 0 || x == 6 || y == 0 || y == 6)
                    || (x >= 2 && x <= 4 && y >= 2 && y <= 4);
                matrix.set(x_start + x, y_start + y, is_black, true);
            }
        }

        let size_isize = SIZE as isize;
        let x0 = x_start as isize - 1;
        let y0 = y_start as isize - 1;
        for dy in 0..9 {
            for dx in 0..9 {
                let xx = x0 + dx;
                let yy = y0 + dy;
                if xx >= 0 && yy >= 0 && xx < size_isize && yy < size_isize {
                    matrix.set(xx as usize, yy as usize, false, true);
                }
            }
        }
    }

    fn place_data(matrix: &mut Matrix, codewords: &[u8]) {
        let mut bit_idx: usize = 0;
        let total_bits: usize = codewords.len() * 8;
        let mut direction: isize = -1;
        let mut y: isize = (SIZE - 1) as isize;
        for x_pair in (0..SIZE).step_by(2).rev() {
            if x_pair == 6 {
                continue;
            }
            for x_offset in 0..2 {
                let x = x_pair - x_offset;

                loop {
                    if y < 0 || (y as usize) >= SIZE {
                        break;
                    }
                    if !matrix.is_reserved(x, y as usize) {
                        if bit_idx >= total_bits {
                            return;
                        }
                        let byte_idx = bit_idx / 8;
                        let bit_offset = 7 - (bit_idx % 8);
                        let bit = (codewords[byte_idx] >> bit_offset) & 1 == 1;
                        matrix.set(x, y as usize, bit, false);
                        bit_idx += 1;
                    }

                    y += direction;
                    if y < 0 || (y as usize) >= SIZE {
                        direction = -direction;
                        y += direction;
                        break;
                    }
                }
            }
        }
    }

    fn find_best_mask(matrix: &Matrix) -> (u8, Matrix) {
        let mut best_mask = 0;
        let mut min_penalty = i32::MAX;
        let mut best_matrix = Matrix::new();

        for mask_pattern in 0..8 {
            let masked_matrix = matrix.apply_mask(mask_pattern);
            let penalty = calculate_penalty(&masked_matrix);
            if penalty < min_penalty {
                min_penalty = penalty;
                best_mask = mask_pattern;
                best_matrix = masked_matrix;
            }
        }
        (best_mask, best_matrix)
    }

    fn draw_format_string(matrix: &mut Matrix, mask: u8) {
        let data = (0b00 << 3) | mask;
        let format_poly = 0b10100110111;
        let mut format_string = (data as u32) << 10;

        while format_string.leading_zeros() < (32 - 15) {
            format_string ^= format_poly << (format_string.leading_zeros() - (32 - 15));
        }

        let final_format = (((data as u32) << 10) | format_string) ^ 0b101010000010010;

        for i in 0..15 {
            let bit = (final_format >> i) & 1 == 1;

            if i < 6 {
                matrix.set(8, i, bit, true);
            } else if i < 8 {
                matrix.set(8, i + 1, bit, true);
            } else {
                matrix.set(8, SIZE - 1 - (14 - i), bit, true);
            }

            if i < 7 {
                matrix.set(SIZE - 1 - i, 8, bit, true);
            } else {
                matrix.set(14 - i, 8, bit, true);
            }
        }
    }

    fn calculate_penalty(matrix: &Matrix) -> i32 {
        let mut penalty = 0;

        for y in 0..SIZE {
            let mut run_color = false;
            let mut run_len = 0;
            for x in 0..SIZE {
                if matrix.get(x, y) == run_color {
                    run_len += 1;
                } else {
                    if run_len >= 5 {
                        penalty += 3 + (run_len - 5);
                    }
                    run_color = matrix.get(x, y);
                    run_len = 1;
                }
            }
            if run_len >= 5 {
                penalty += 3 + (run_len - 5);
            }
        }

        for y in 0..(SIZE - 1) {
            for x in 0..(SIZE - 1) {
                let color = matrix.get(x, y);
                if matrix.get(x + 1, y) == color
                    && matrix.get(x, y + 1) == color
                    && matrix.get(x + 1, y + 1) == color
                {
                    penalty += 3;
                }
            }
        }

        let dark_modules = matrix.grid.iter().filter(|&&b| b).count();
        let total_modules = SIZE * SIZE;
        let dark_percent = (dark_modules * 100) / total_modules;
        let prev_multiple_of_5 = dark_percent / 5 * 5;
        let next_multiple_of_5 = prev_multiple_of_5 + 5;
        let penalty4a = (50 - prev_multiple_of_5 as i32).abs() / 5;
        let penalty4b = (50 - next_multiple_of_5 as i32).abs() / 5;
        penalty += (penalty4a.min(penalty4b)) * 10;

        penalty
    }

    pub fn interleave_codewords(data: &[u8], ec: &[u8]) -> Vec<u8> {
        let mut result = vec![0; data.len() + ec.len()];
        let mut data_idx = 0;
        let mut ec_idx = 0;

        while data_idx < data.len() || ec_idx < ec.len() {
            if data_idx < data.len() {
                result[data_idx + ec_idx] = data[data_idx];
                data_idx += 1;
            }
            if ec_idx < ec.len() {
                result[data_idx + ec_idx] = ec[ec_idx];
                ec_idx += 1;
            }
        }
        result
    }
}

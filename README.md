2D Fast Fourier Transform (FFT) & Image Processing Pipeline in RISC-V Assembly (RVV)

Course: Computer Architecture & Assembly Language (CAAL)
Group: :)
Team Members: Rafia Amin, Sana Shakeel, Reham Hafeez, Younus Javed

Overview

This project implements a complete, self-contained 2D Fast Fourier Transform
(FFT) and frequency-domain image processing pipeline written in C and
hand-optimized 64-bit RISC-V Assembly (RV64GCV), utilizing the RISC-V Vector
(RVV) Extension.

The pipeline performs 2D forward transforms via row-column decomposition,
computes logarithmic magnitude spectra, applies a frequency-domain Gaussian
High-Pass Filter (HPF) for edge extraction, reconstructs filtered images in the
spatial domain via the 2D Inverse FFT (IFFT), and saves results to disk using
direct Linux assembly syscalls. The system operates with zero external math
library dependencies by providing custom, standalone assembly implementations of
trigonometric, exponential, square-root, and logarithmic functions.

Project Structure & Milestone Progression

The project was developed across four progressive milestones, organized into
dedicated Git branches:

2D-FFT/
├── Milestone 1 (milestone-1) : Pure C Reference Implementation
│   ├── Custom math kernels (Taylor series sin, cos, exp, integer log2)
│   ├── Iterative & recursive 1D Cooley–Tukey FFT kernels
│   ├── 2D FFT via row-column matrix decomposition
│   └── Gaussian high-pass filtering for spatial edge detection
│
├── Milestone 2 (milestone-2) : Scalar RISC-V Assembly (RV64F)
│   ├── Hand-written assembly math primitives & heap-allocated twiddle factors
│   ├── In-place bit-reversal permutation
│   ├── Recursive divide-and-conquer vs. iterative triple-loop implementations
│   └── Detailed stack frame, cycle count, and memory analysis
│
├── Milestone 3 (milestone-3) : RISC-V Vector Extension (RV64GCV)
│   ├── Vectorized twiddle factor generator (minimax polynomial & recurrence relation)
│   ├── Parallel bit-reversal index calculation & vector gather (`vluxei32.v`)
│   ├── Vectorized iterative butterfly engine with strided loads (`vlse32.v`)
│   └── Dynamic VLEN-adaptive chunking supporting transforms up to N = 1024
│
└── Milestone 4 (milestone-4) : Full 2D Image Pipeline & Real-Time Application
    ├── End-to-end 2D FFT/IFFT driver with column gather-scatter buffers
    ├── Custom Newton-Raphson `my_sqrt` & polynomial `my_log` in assembly
    ├── Frequency-domain Gaussian HPF edge isolation
    ├── Bare-metal Linux file I/O syscalls (`openat`, `write`, `close`)
    ├── Host visualization utility using `stb_image_write.h`
    └── Bonus: Real-time live-stream edge detection via shared memory IPC

Key Features & Architecture

1. Vectorized Cooley–Tukey FFT Engine (RVV)

  - Decimation-In-Time (DIT): Operates on power-of-two problem sizes
    (N \in \{8, 16, 32, \dots, 1024\}).
  - Adaptive Vectorization: Uses vsetvli to adapt to any physical VLEN
    (\ge 128\text{ bits}) dynamically without code modification.
  - Strided Access: Leverages vlse32.v to fetch twiddle factors with variable
    stride spacing (N/M \times 4\text{ bytes}) across butterfly stages.
  - Unit-Stride Butterfly Computations: Real and imaginary data paths execute in
    parallel across vector lanes using vfmul.vv, vfadd.vv, and vfsub.vv.

2. Standalone Math Subroutines

To ensure independence from the standard C math library (libm), all
transcendental and arithmetic operations are implemented natively:

  - my_sin / my_cos: Range-reduced to [0, \pi/2] with a 4-term Horner minimax
    polynomial evaluation.
  - my_exp: Argument-reduced Taylor series expansion with reciprocal handling
    for negative exponents.
  - my_sqrt: 5-iteration single-precision Newton–Raphson solver.
  - my_log: Unbiased IEEE-754 exponent extraction with a 4-term polynomial
    expansion evaluated over normalized mantissa values.

3. Column-Wise 2D Processing Strategy

Rather than computing an explicit, costly in-place 2D matrix transpose, the
column FFT phase employs a localized contiguous scratchpad buffer pattern:

1.  Allocate temporary contiguous column buffers col_r and col_i of length N.
2.  Gather non-contiguous column elements (xr[r * N + c]) into the contiguous
    buffer.
3.  Execute the unit-stride vectorized 1D FFT.
4.  Scatter the results back into the row-major 2D grid.

This isolates strided memory penalty to simple gather/scatter loops, enabling
the compute-heavy butterfly core to run with optimal unit-stride cache
efficiency.

4. Frequency-Domain Gaussian High-Pass Filter

To prevent the spatial ringing artifacts (Gibbs phenomenon) inherent to ideal
box-cut rectangular filters, the pipeline implements a smooth, circular Gaussian
transfer function:
H[u, v] = 1 - \exp\left(-\frac{D^2(u, v)}{2\sigma^2}\right), \quad D^2(u, v) = \min(u, N-u)^2 + \min(v, N-v)^2
Low-frequency DC components are smoothly attenuated to zero, isolating
high-frequency edge contours.

Build and Execution Guide

Prerequisites

  - Cross-Compiler: riscv64-unknown-elf-gcc (configured with rv64gcv support)
  - Emulator: qemu-riscv64 (v8.0+ with Vector 1.0 support)
  - Host Compiler: gcc (with libm and stb_image_write.h)
  - Python (Optional for Verification): python3, numpy, matplotlib,
    opencv-python

1. Build and Run the 2D RISC-V Assembly Pipeline

# Clone repository and switch to Milestone 4 branch
git clone https://github.com/rafiya793/2D-FFT.git
cd 2D-FFT
git checkout milestone-4

# Compile the assembly source
riscv64-unknown-elf-gcc -march=rv64gcv -mabi=lp64d fft_2d.s -o fft_2d -lm

# Execute under QEMU with vector support enabled
qemu-riscv64 -cpu rv64,v=on ./fft_2d

Executing the binary writes raw floating-point magnitude and edge arrays into
fft_result_8.bin, fft_result_16.bin, and fft_result_32.bin.

2. Render Spectrum & Edge PNG Images

# Compile and run the host-side visualizer
gcc visualize_test_2.c -o visualize_test_2 -lm
./visualize_test_2

This generates output images (fft_output_*.png and edges_output_*.png) for all
problem dimensions.

3. Verify Numerical Accuracy Against Python NumPy Reference

python3 validate_m4.py

Performance & Validation Summary

1. Numerical Verification

All intermediate and final outputs from QEMU were dumped as raw binary
single-precision floats and compared value-for-value against a Python NumPy
baseline.

| Stage           | Absolute Error (vs. NumPy) | Verification Status |
| --------------- | :------------------------: | :-----------------: |
| 1D FFT Output   | `0.00e+00`                 | **PASS**            |
| 2D FFT Spectrum | $\le 1.57 \times 10^{-5}$  | **PASS**            |
| IFFT Roundtrip  | $\le 2.38 \times 10^{-7}$  | **PASS**            |
| Twiddle Factors | `0.00e+00`                 | **PASS**            |
| DC Attenuation  | `0.0000`                   | **PASS**            |

2. Hardware Scaling & Profile (N \times N)

Measured cycle counts using the RISC-V rdcycle CSR under QEMU emulation:

| Dimension                     | Total Cycles | Peak Stack Usage         | Dynamic Heap Footprint   | Theoretical Complexity      |
| :---------------------------: | :----------: | :----------------------: | :----------------------: | :-------------------------: |
| **$8 \times 8$**              | 4,501,423    | 432 B                    | 1,568 B                  | $\mathcal{O}(N^2 \log_2 N)$ |
| **$16 \times 16$**            | 4,850,708    | 528 B                    | 6,208 B                  | $\mathcal{O}(N^2 \log_2 N)$ |
| **$32 \times 32$**            | 15,980,965   | 720 B                    | 24,704 B                 | $\mathcal{O}(N^2 \log_2 N)$ |
| **$512 \times 512$** *(Est.)* | —            | $\approx 2,048\text{ B}$ | $\approx 6.29\text{ MB}$ | $\mathcal{O}(N^2 \log_2 N)$ |

Profiling Observations:

  - Startup Amortization: The cycle difference between 8 \times 8 and
    16 \times 16 scale shows a sub-linear increase (1.08\times) due to the
    amortization of one-time runtime setup costs, heap allocation overhead, and
    JIT translation.
  - Row vs. Column FFT Breakdown: For 32 \times 32, row-wise transforms account
    for 45.2% of execution time, while column transforms account for 54.8%. The
    minor 9.6% difference represents the entire cost of the gather/scatter
    buffering phase.

Bonus: Real-Time Live-Stream Edge Detection

As an extension to Milestone 4, the assembly pipeline was integrated into a live
video streaming system:

  - Host Capture Thread: Captures video frames from an active webcam in real
    time, converts frames to grayscale, downsamples to 32 \times 32, and writes
    to a shared POSIX memory segment (mmap).
  - QEMU Assembly Engine: Continuously reads the shared buffer, executes the 2D
    forward FFT, applies the Gaussian high-pass filter, computes the 2D inverse
    FFT, and writes back the reconstructed edges.
  - Display Pipeline: The host reads the processed edge array and renders an
    upscaled real-time edge contour feed.

Demonstration Video: Live Stream Edge Detection Demo

Repository Branches

  - milestone-1: Clean C implementation of iterative/recursive FFTs, math
    approximations, and verification tests.
  - milestone-2: Scalar RISC-V assembly with recursive vs. iterative performance
    benchmarks.
  - milestone-3: Vectorized (RVV) 1D FFT implementation and twiddle factor
    recurrence kernels.
  - milestone-4: Full 2D FFT pipeline, Gaussian HPF edge detection, file I/O
    syscalls, and live-stream IPC.

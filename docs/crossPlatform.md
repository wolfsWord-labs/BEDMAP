# Cross-platform agreement

Seven VS-SEG plans (VS-SEG-001, 008, 015, 018, 094, 174, 222) computed on Windows 11, macOS (Apple M3) and Linux (Ubuntu 26.04), each on its GPU with physicsTmr10, physicsTps and pksTmr10, and on its CPU (double precision) with physicsTmr10 for VS-SEG-008 and VS-SEG-018; the same code, settings and sectors tables everywhere.  Compared with `tools/compareOutputs.py`: runs matched by RTPLAN UID and profile; relative differences over the voxels at or above 10 % of the maximum dose (or BED), absolute differences wherever both have a value on the head grid.  Each row gives the largest value over the runs (the smallest for the share within 2 %; 100 % means a local 2 %/1 mm gamma of 100 % without a search).

| compared | with | profile | runs | dose: largest relative difference (%) | BED: largest relative difference (%) | dose: largest absolute difference (Gy) | BED: largest absolute difference (Gy) | voxels within 2 % |
|---|---|---|---|---|---|---|---|---|
| Windows, CPU | Windows, GPU (CUDA / Vulkan) | physicsTmr10 | 2 | 0.0028 | 0.0014 | 0.0031 | 0.0019 | 100.00 % |
| macOS, GPU (Metal) | Windows, GPU | physicsTmr10 | 7 | 0.0002 | 0.0001 | 0.00026 | 0.00049 | 100.00 % |
| macOS, GPU (Metal) | Windows, GPU | physicsTps | 7 | 0.0001 | 0.0001 | 2.3e-05 | 0.00049 | 100.00 % |
| macOS, GPU (Metal) | Windows, GPU | pksTmr10 | 7 | 0.0002 | 0.0003 | 8.4e-05 | 0.0028 | 100.00 % |
| Linux, GPU (Vulkan) | Windows, GPU | physicsTmr10 | 7 | 0.0228 | 0.0028 | 0.0099 | 0.013 | 100.00 % |
| Linux, GPU (Vulkan) | Windows, GPU | physicsTps | 7 | 0.0025 | 0.0027 | 0.0003 | 0.012 | 100.00 % |
| Linux, GPU (Vulkan) | Windows, GPU | pksTmr10 | 7 | 0.0002 | 0.0003 | 7.6e-05 | 0.0028 | 100.00 % |
| macOS, CPU | Windows, CPU | physicsTmr10 | 2 | 0.0000 | 0.0000 | 3.8e-06 | 3e-05 | 100.00 % |
| Linux, CPU | Windows, CPU | physicsTmr10 | 2 | 0.0000 | 0.0000 | 1.9e-09 | 0 | 100.00 % |
| macOS, CPU | macOS, GPU | physicsTmr10 | 2 | 0.0028 | 0.0015 | 0.0031 | 0.0019 | 100.00 % |
| Linux, CPU | Linux, GPU | physicsTmr10 | 2 | 0.0051 | 0.0036 | 0.0039 | 0.003 | 100.00 % |

Devices:

- Windows, CPU against Windows, GPU (CUDA / Vulkan): first GPU: NVIDIA GeForce RTX 3060 Laptop GPU (CUDA, CuPy), GPU: NVIDIA GeForce RTX 3060 Laptop GPU (Vulkan); second CPU.
- macOS, GPU (Metal) against Windows, GPU: first GPU: NVIDIA GeForce RTX 3060 Laptop GPU (CUDA, CuPy), GPU: NVIDIA GeForce RTX 3060 Laptop GPU (Vulkan); second GPU: Apple M3 (Metal), GPU: Apple M3 (Metal, WebGPU, wgpu).
- Linux, GPU (Vulkan) against Windows, GPU: first GPU: NVIDIA GeForce RTX 3060 Laptop GPU (CUDA, CuPy), GPU: NVIDIA GeForce RTX 3060 Laptop GPU (Vulkan); second GPU: AMD Radeon R7 200 Series (RADV OLAND) (Vulkan), GPU: AMD Radeon R7 200 Series (RADV OLAND) (Vulkan, WebGPU, wgpu).
- macOS, CPU against Windows, CPU: first CPU; second CPU.
- Linux, CPU against Windows, CPU: first CPU; second CPU.
- macOS, CPU against macOS, GPU: first GPU: Apple M3 (Metal), GPU: Apple M3 (Metal, WebGPU, wgpu); second CPU.
- Linux, CPU against Linux, GPU: first GPU: AMD Radeon R7 200 Series (RADV OLAND) (Vulkan), GPU: AMD Radeon R7 200 Series (RADV OLAND) (Vulkan, WebGPU, wgpu); second CPU.

pksTmr10 runs on CuPy where an NVIDIA card has it (Windows here) and on WebGPU elsewhere (Metal, Vulkan): the pksTmr10 rows compare the two implementations as well.  microDiamondDerived and filmDerived take the code path of physicsTmr10 with other tables and were not run here.  The test suite: the CPU golden values hold to the last bit on Windows and Linux (x86-64); on macOS (arm64) they differ by up to 6.5e-7 relative (single-precision steps of the CPU engine).

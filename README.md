# GNFS Kotlin Multiplatform

Android-first Kotlin Multiplatform library with a C++ engine built by the NDK.

The native core includes an arbitrary-precision integer type backed by GMP
6.3.0, a base-m polynomial-pair selector, and rational/algebraic factor-base
generation. It also has a bounded two-dimensional relation sieve that exactly
checks candidate norms for smoothness over those bases, plus sparse parity
matrix construction with iterative singleton-column filtering and a bounded
sparse GF(2) dependency solver. The square-root support computes the rational
square root and verifies a supplied algebraic-root witness before GCD factor
extraction. The native core now also has validated finite extension-field
arithmetic and a conservative coefficient bound for an integral power-basis
algebraic square root, including checked square roots within those finite
fields. It can lift a square root modulo successive powers of an inert prime
through the coefficient bound, center the reconstructed coefficients, evaluate
at the selected root modulo N, and verify the resulting square witness. The
caller currently supplies an inert prime; automatic prime selection and a
complete factoring pipeline are not implemented. GMP is built for each Android ABI during the native build. The
first build downloads the pinned GMP source archive; offline builds can pass
`-PgmpSourceUrl=file:///path/to/gmp-6.3.0.tar.xz`. The selector constructs a
valid pair but does not optimize polynomial quality, and the library does not
factor numbers yet. The sieve does not use large-prime variants, and large
matrices need a block-Wiedemann solver.

## Open and run in Android Studio

Open this directory as a project, let Gradle sync, select the `demo` run
configuration, and launch it on an emulator or Android device. The demo app
loads the native library through the KMP API and displays its engine version.

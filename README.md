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
`Gnfs.findFactor` API connects the stages and searches for suitable inert
primes; it returns null when its bounded relation and prime searches find no
factor. Relation collection supports one residual large prime on each norm
side. The call is CPU-intensive and should run off the Android main thread.
GMP is built for each Android ABI during the native build. The
first build downloads the pinned GMP source archive; offline builds can pass
`-PgmpSourceUrl=file:///path/to/gmp-6.3.0.tar.xz`. This end-to-end path has only
been checked on small semiprimes. Polynomial selection is not optimized, the
sieve does not use large-prime variants, and large matrices need a
block-Wiedemann solver; it is not production-scale yet.

## Open and run in Android Studio

Open this directory as a project, let Gradle sync, select the `demo` run
configuration, and launch it on an emulator or Android device. The demo app
loads the native library through the KMP API and displays its engine version.

## Native factorization smoke check

With a host C++ compiler and GMP development files installed, run
`GMP_PREFIX=/path/to/gmp sh gnfs-native/run-host-smoke.sh`. The check factors two
small semiprimes through the complete native pipeline.

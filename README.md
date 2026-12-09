# GNFS Kotlin Multiplatform

Android-first Kotlin Multiplatform library with a C++ engine built by the NDK.

The native core now includes an arbitrary-precision integer type backed by
GMP 6.3.0, built for each Android ABI during the native build. The first build
downloads the pinned GMP source archive; offline builds can pass
`-PgmpSourceUrl=file:///path/to/gmp-6.3.0.tar.xz`. The library does not factor
numbers yet; GNFS stages will be built on this arithmetic layer.

## Open and run in Android Studio

Open this directory as a project, let Gradle sync, select the `demo` run
configuration, and launch it on an emulator or Android device. The demo app
loads the native library through the KMP API and displays its engine version.

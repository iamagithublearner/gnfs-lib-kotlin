# GNFS Kotlin Multiplatform

Android-first Kotlin Multiplatform library with a C++ engine built by the NDK.

The current slice only wires the Kotlin API to the native library. It does not
factor numbers yet. The next implementation step is choosing and building the
native arbitrary-precision arithmetic layer, then adding GNFS stages behind
this boundary.

## Open and run in Android Studio

Open this directory as a project, let Gradle sync, select the `demo` run
configuration, and launch it on an emulator or Android device. The demo app
loads the native library through the KMP API and displays its engine version.

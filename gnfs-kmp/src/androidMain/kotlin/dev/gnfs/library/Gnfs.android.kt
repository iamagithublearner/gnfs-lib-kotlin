package dev.gnfs.library

internal actual fun platformEngineVersion(): String = GnfsNative.engineVersion()

internal object GnfsNative {
    init {
        System.loadLibrary("gnfs")
    }

    @JvmStatic
    external fun engineVersion(): String
}

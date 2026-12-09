package dev.gnfs.library

internal actual fun platformEngineVersion(): String = GnfsNative.engineVersion()
internal actual fun platformFindFactor(n: String): String? = GnfsNative.findFactor(n)

internal object GnfsNative {
    init {
        System.loadLibrary("gnfs")
    }

    @JvmStatic
    external fun engineVersion(): String

    @JvmStatic
    external fun findFactor(n: String): String?
}

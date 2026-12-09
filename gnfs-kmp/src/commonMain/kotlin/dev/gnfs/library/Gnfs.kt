package dev.gnfs.library

/** Entry point for the General Number Field Sieve library. */
public object Gnfs {
    /** Returns the native engine version, primarily for diagnostics. */
    public fun engineVersion(): String = platformEngineVersion()

    /** Returns one nontrivial factor of n, or null when this bounded GNFS run finds none. */
    public fun findFactor(n: String): String? = platformFindFactor(n)
}

internal expect fun platformEngineVersion(): String
internal expect fun platformFindFactor(n: String): String?

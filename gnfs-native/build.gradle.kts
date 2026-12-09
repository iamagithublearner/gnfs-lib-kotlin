plugins {
    id("com.android.library")
}

val gmpSourceUrl = providers.gradleProperty("gmpSourceUrl").orNull

android {
    namespace = "dev.gnfs.nativeengine"
    compileSdk = 36
    ndkVersion = "28.2.13676358"

    defaultConfig {
        minSdk = 23
        externalNativeBuild {
            cmake {
                cppFlags += "-std=c++20"
                if (gmpSourceUrl != null) arguments += "-DGMP_SOURCE_URL=$gmpSourceUrl"
            }
        }
    }

    externalNativeBuild {
        cmake {
            path = file("src/main/cpp/CMakeLists.txt")
            version = "4.1.2"
        }
    }
}

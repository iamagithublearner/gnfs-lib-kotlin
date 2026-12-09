plugins {
    id("org.jetbrains.kotlin.multiplatform")
    id("com.android.kotlin.multiplatform.library")
}

kotlin {
    android {
        namespace = "dev.gnfs.library"
        compileSdk = 36
        minSdk = 23
    }

    sourceSets {
        androidMain.dependencies {
            implementation(project(":gnfs-native"))
        }
    }
}

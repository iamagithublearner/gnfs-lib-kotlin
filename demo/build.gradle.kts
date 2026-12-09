plugins {
    id("com.android.application")
}

android {
    namespace = "dev.gnfs.demo"
    compileSdk = 36

    defaultConfig {
        applicationId = "dev.gnfs.demo"
        minSdk = 23
        targetSdk = 35
        versionCode = 1
        versionName = "0.1.0"
    }
}

dependencies {
    implementation(project(":gnfs-kmp"))
}

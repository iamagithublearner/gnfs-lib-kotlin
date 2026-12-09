package dev.gnfs.demo

import android.app.Activity
import android.os.Bundle
import android.widget.TextView
import dev.gnfs.library.Gnfs.engineVersion

class MainActivity : Activity() {
    override fun onCreate(savedInstanceState: Bundle?) {
        super.onCreate(savedInstanceState)
        val status = TextView(this)
        status.text = "GNFS native engine: " + engineVersion()
        status.textSize = 20f
        status.setPadding(32, 64, 32, 32)
        setContentView(status)
    }
}

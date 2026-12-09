package dev.gnfs.demo;

import android.app.Activity;
import android.os.Bundle;
import android.widget.TextView;
import dev.gnfs.library.Gnfs;

public final class MainActivity extends Activity {
    @Override
    protected void onCreate(Bundle savedInstanceState) {
        super.onCreate(savedInstanceState);
        TextView status = new TextView(this);
        status.setText("GNFS native engine: " + Gnfs.INSTANCE.engineVersion());
        status.setTextSize(20);
        status.setPadding(32, 64, 32, 32);
        setContentView(status);

    }
}

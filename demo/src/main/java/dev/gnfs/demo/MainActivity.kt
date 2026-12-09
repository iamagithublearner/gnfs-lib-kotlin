package dev.gnfs.demo

import android.app.Activity
import android.os.Bundle
import android.text.InputType
import android.view.ViewGroup
import android.widget.Button
import android.widget.EditText
import android.widget.LinearLayout
import android.widget.ScrollView
import android.widget.TextView
import dev.gnfs.library.Gnfs.findFactor
import java.math.BigInteger
import java.util.ArrayDeque
import java.util.Locale
import java.util.concurrent.Executors

class MainActivity : Activity() {
    private val executor = Executors.newSingleThreadExecutor()
    private lateinit var numberInput: EditText
    private lateinit var factorButton: Button
    private lateinit var result: TextView

    override fun onCreate(savedInstanceState: Bundle?) {
        super.onCreate(savedInstanceState)

        val padding = (24 * resources.displayMetrics.density).toInt()
        val content = LinearLayout(this).apply {
            orientation = LinearLayout.VERTICAL
            setPadding(padding, padding, padding, padding)
        }

        content.addView(TextView(this).apply {
            text = "GNFS factorization demo"
            textSize = 22f
        })

        numberInput = EditText(this).apply {
            setText("928")
            hint = "Enter a positive integer"
            inputType = InputType.TYPE_CLASS_NUMBER
            setSingleLine(true)
        }
        content.addView(numberInput, matchWidth())

        factorButton = Button(this).apply {
            text = "Factor"
            setOnClickListener { factorInput() }
        }
        content.addView(factorButton, matchWidth())

        result = TextView(this).apply {
            text = "Enter a number to find its prime factorization."
            textSize = 18f
            setPadding(0, padding, 0, 0)
        }
        content.addView(result, matchWidth())

        setContentView(ScrollView(this).apply { addView(content) })
    }

    override fun onDestroy() {
        executor.shutdownNow()
        super.onDestroy()
    }

    private fun factorInput() {
        val input = numberInput.text.toString().trim()
        val number = try {
            BigInteger(input)
        } catch (_: NumberFormatException) {
            result.text = "Enter a valid positive integer."
            return
        }
        if (number <= BigInteger.ONE) {
            result.text = "Enter an integer greater than 1."
            return
        }

        factorButton.isEnabled = false
        result.text = "Factoring $number…"
        executor.execute {
            val startTime = System.currentTimeMillis()
            val outcome = try {
                val factors = factorFully(number)
                val durationMs = System.currentTimeMillis() - startTime
                "$number = ${formatFactors(factors)}\nTime: ${formatDuration(durationMs)}"
            } catch (error: Exception) {
                val durationMs = System.currentTimeMillis() - startTime
                val message = error.message ?: "Could not complete the factorization."
                "$message\nTime: ${formatDuration(durationMs)}"
            }
            runOnUiThread {
                if (!isFinishing && !isDestroyed) {
                    result.text = outcome
                    factorButton.isEnabled = true
                }
            }
        }
    }

    private fun formatDuration(millis: Long): String {
        return if (millis < 1000) {
            "$millis ms"
        } else {
            String.format(Locale.ROOT, "%.2f s", millis / 1000.0)
        }
    }

    private fun factorFully(number: BigInteger): List<BigInteger> {
        val pending = ArrayDeque<BigInteger>()
        val factors = mutableListOf<BigInteger>()
        pending.add(number)

        while (pending.isNotEmpty()) {
            val current = pending.removeLast()
            if (current.isProbablePrime(40)) {
                factors.add(current)
                continue
            }

            val factorText = findFactor(current.toString())
                ?: error("GNFS could not split $current; no complete factorization was produced.")
            val factor = BigInteger(factorText)
            val (cofactor, remainder) = current.divideAndRemainder(factor)
            check(factor > BigInteger.ONE && factor < current && remainder == BigInteger.ZERO) {
                "The native engine returned an invalid factor for $current."
            }
            pending.add(factor)
            pending.add(cofactor)
        }
        return factors.sorted()
    }

    private fun formatFactors(factors: List<BigInteger>): String =
        factors.groupingBy { it }.eachCount().entries.joinToString(" × ") { (prime, exponent) ->
            if (exponent == 1) prime.toString() else "$prime^$exponent"
        }

    private fun matchWidth() = LinearLayout.LayoutParams(
        ViewGroup.LayoutParams.MATCH_PARENT,
        ViewGroup.LayoutParams.WRAP_CONTENT,
    )
}

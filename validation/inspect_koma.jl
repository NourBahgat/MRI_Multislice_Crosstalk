
using KomaMRI

output = joinpath(
    @__DIR__,
    "..",
    "results",
    "validation",
    "koma_api_inspection.txt"
)

open(output, "w") do io
    println(io, "KomaMRI version: ", pkgversion(KomaMRI))
    println(io, "\nScanner methods:")
    show(io, MIME("text/plain"), methods(Scanner))

    println(io, "\n\nPhantom methods:")
    show(io, MIME("text/plain"), methods(Phantom))

    println(io, "\n\nread_seq methods:")
    show(io, MIME("text/plain"), methods(read_seq))

    println(io, "\n\nsimulate methods:")
    show(io, MIME("text/plain"), methods(simulate))

    println(io, "\n\nBlochDict methods:")
    show(io, MIME("text/plain"), methods(BlochDict))

    println(io, "\n\nScanner fields:")
    println(io, fieldnames(Scanner))

    println(io, "\n\nPhantom fields:")
    println(io, fieldnames(Phantom))

    println(io, "\n\nBlochDict type:")
    println(io, typeof(BlochDict))

    println(io, "\n\nKomaMRI API inspection completed.")
end

println("Saved: ", output)

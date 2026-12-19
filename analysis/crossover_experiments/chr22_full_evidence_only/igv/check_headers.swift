import Foundation
import Vision
import ImageIO

let folder = URL(fileURLWithPath: CommandLine.arguments[1])
let files = try FileManager.default.contentsOfDirectory(at: folder, includingPropertiesForKeys: nil)
for url in files.sorted(by: { $0.lastPathComponent < $1.lastPathComponent })
    where url.pathExtension == "png" && !url.lastPathComponent.hasPrefix("pilot-") {
    guard let source = CGImageSourceCreateWithURL(url as CFURL, nil),
          let image = CGImageSourceCreateImageAtIndex(source, 0, nil),
          let header = image.cropping(to: CGRect(x: 0, y: 0, width: image.width, height: 18))
    else { print("\(url.lastPathComponent)\tUNREADABLE"); continue }
    let request = VNRecognizeTextRequest()
    request.recognitionLevel = .accurate
    request.usesLanguageCorrection = false
    try VNImageRequestHandler(cgImage: header, options: [:]).perform([request])
    let labels = request.results?.compactMap { $0.topCandidates(1).first?.string } ?? []
    print("\(url.lastPathComponent)\t\(labels.joined(separator: " "))")
}

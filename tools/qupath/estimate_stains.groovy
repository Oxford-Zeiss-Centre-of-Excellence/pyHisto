// QuPath 0.7.0 headless stain-vector estimation, mirroring EstimateStainVectorsCommand + "Auto" button.
// Usage: QuPath script -i img.png -a out.json [-a x,y,w,h] [-a smooth|raw] [-a mode|R,G,B] estimate_stains.groovy
import qupath.lib.analysis.algorithms.EstimateStainVectors
import qupath.lib.color.*
import qupath.lib.regions.RegionRequest
import qupath.lib.common.GeneralTools
import qupath.lib.io.GsonTools

def outPath = args.size() > 0 ? args[0] : null
def imageData = getCurrentImageData()
def server = imageData.getServer()
int x = 0, y = 0, w = server.getWidth(), h = server.getHeight()
if (args.size() > 1) { (x, y, w, h) = args[1].split(',').collect { it.trim() as int } }

// Reference stains: only names + vectors (used for ordering stain1/stain2) and initial background
def ref = new ColorDeconvolutionStains("PSR-FG",
        StainVector.createStainVector("PSR", 0.20, 0.85, 0.48),
        StainVector.createStainVector("FG",  0.90, 0.25, 0.36),
        255, 255, 255)

// Same region/downsample rule as the GUI (MAX_PIXELS = 4000*4000)
double downsample = Math.max(1, Math.sqrt((w * h) / (4000d * 4000d)))
def request = RegionRequest.createInstance(imageData.getServerPath(), downsample, x, y, w, h)
def img = server.readRegion(request)
boolean smooth = args.size() <= 2 || args[2] != 'raw'
if (smooth) img = EstimateStainVectors.smoothImage(img)   // GUI applies 2x 3x3 mean filter

// Background = per-channel mode (GUI asks "use modal values?" -> YES)
int[] rgb = img.getRGB(0, 0, img.getWidth(), img.getHeight(), null, 0, img.getWidth())
int[] mode = EstimateStainVectors.getModeRGB(rgb)
if (args.size() > 3 && args[3] != 'mode') mode = args[3].split(',').collect { it.trim() as int } as int[]
def stains = ref.changeMaxValues(mode[0], mode[1], mode[2])

// GUI "Auto" defaults: minOD 0.05, maxOD 1.0, ignore 1 %, checkColors false
def est = EstimateStainVectors.estimateStains(img, stains, 0.05, 1.0, 1.0, false)

def vec = { s -> [name: s.getName(), rgb: [s.getRed(), s.getGreen(), s.getBlue()], residual: s.isResidual()] }
def result = [qupath: GeneralTools.getVersion(), region: [x, y, w, h], downsample: downsample,
              background: [est.getMaxRed(), est.getMaxGreen(), est.getMaxBlue()],
              stains: (1..3).collect { vec(est.getStain(it)) },
              qupathString: ColorDeconvolutionStains.getColorDeconvolutionStainsAsString(est, 5)]
def json = GsonTools.getInstance(true).toJson(result)
println json
if (outPath) new File(outPath).text = json

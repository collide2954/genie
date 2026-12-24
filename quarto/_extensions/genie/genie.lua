-- The genie shortcode shows the page of a genie web viewer from a JSON file of options, as in
--
--   {{< genie brca1.json >}}
--
-- An HTML page gets the viewer with the data of its files in the page, so the page works
-- without a server. For a page with large files, such as reads or signals, genie-cli puts the parts
-- of the files at the reference of the page in it. Other formats, such as PDF, get a PNG image of the same page
-- from genie-cli. genie-cli must be on the PATH for these. The path of the JSON file is relative to
-- the document, and the paths in the options are relative to the JSON file. The same is true for the
-- addresses of tracks that name no server.

local VERSION = "0.5.0"
local count = 0

-- Stops the document with a message. In Quarto, the function error only writes its message, so the
-- document would go on without the figure or with an old image.
local function stop(message)
  assert(false, message)
end

-- Gives the bytes of a file.
local function read(path)
  local file, problem = io.open(path, "rb")
  if not file then
    stop("genie cannot read " .. path .. ". " .. tostring(problem))
  end
  local bytes = file:read("a")
  file:close()
  return bytes
end

-- Gives the options in a JSON file. The JSON functions of Pandoc need less than a second for 1 MB
-- of data. The functions of Quarto need minutes, because they copy a text again at each tab and
-- line end in it.
local function options_in(path)
  local ok, options = pcall(pandoc.json.decode, read(path), false)
  if not ok or type(options) ~= "table" then
    stop("The file " .. path .. " must have the options of a page in JSON.")
  end
  return options
end

-- Gives the tracks of the options.
local function tracks_of(options)
  return type(options.tracks) == "table" and options.tracks or {}
end

-- Gives a data URL with the bytes of a file.
local function data_url(path)
  return "data:application/octet-stream;base64," .. quarto.base64.encode(read(path))
end

-- Puts the data of the files that the options name in the options, as data URLs. They are the
-- reference, the sample table and the files of the tracks. The genome of the reference is only
-- for the reads of CRAM files, which genie-cli puts in the page, so it stays out.
local function embed(options, folder)
  local reference = options.reference
  if type(reference) == "table" then
    reference.genome = nil
    if reference.path then
      reference.sequence = data_url(pandoc.path.join({ folder, reference.path }))
      reference.path = nil
    end
  end
  local files = { options.samples }
  for _, track in ipairs(tracks_of(options)) do
    table.insert(files, track)
  end
  for _, file in ipairs(files) do
    if type(file) == "table" and file.path then
      file.data = data_url(pandoc.path.join({ folder, file.path }))
      file.path = nil
    end
  end
  return options
end

-- The types of tracks that get a part of their file from genie-cli. They are the reads of BAM and
-- CRAM files, the signals of bigWig and bedGraph files, the contacts of Hi-C maps, and the lines of
-- GFF3 and GTF files.
local CUT = {
  bam = true,
  cram = true,
  bigwig = true,
  bw = true,
  bedgraph = true,
  bdg = true,
  hic = true,
  cool = true,
  mcool = true,
  gff3 = true,
  gff = true,
  gtf = true,
}

-- True for a track that gets a part of the file at its path. The type of the track gives its type,
-- else the name of the track does, as in the viewer.
local function is_cut(track)
  local kind = track.type
  if kind == nil and type(track.name) == "string" then
    kind = track.name:lower():gsub("%.gz$", ""):match("%.([^.]+)$")
  end
  return track.path ~= nil and type(kind) == "string" and CUT[kind:lower()] == true
end

-- The options of a page with the data of its files, from genie-cli. genie-cli cuts the files of
-- reads, signals, contacts and annotations for the reference of the page.
local function page(file)
  return pandoc.system.with_temporary_directory("genie", function(folder)
    local output = pandoc.path.join({ folder, "page.json" })
    local ok, problem = pcall(pandoc.pipe, "genie-cli", { "page", file, output }, "")
    if not ok then
      stop("genie-cli cannot make the page of " .. file .. ". " .. tostring(problem))
    end
    return options_in(output)
  end)
end

-- Gives an address of a track as the page needs it. An address without a server is relative to the
-- JSON file in the options, and to the document in the page. The folder is that of the JSON file.
local function address(url, folder)
  if type(url) ~= "string" or folder == "." or url:match("^%a[%w+.-]*:") or url:match("^/") then
    return url
  end
  return folder:gsub("\\", "/") .. "/" .. url
end

-- The viewer for an HTML page. The script genie-quarto.js opens it when it comes into view.
local function viewer(file, folder)
  quarto.doc.add_html_dependency({
    name = "genie",
    version = VERSION,
    scripts = { "genie-wasm.js", "genie.js", "genie-quarto.js" },
  })
  local options = options_in(file)
  local cuts = false
  for _, track in ipairs(tracks_of(options)) do
    cuts = cuts or (type(track) == "table" and is_cut(track))
  end
  if cuts then
    options = page(file)
  else
    options = embed(options, pandoc.path.directory(file))
  end
  for _, track in ipairs(tracks_of(options)) do
    if type(track) == "table" then
      track.url = address(track.url, folder)
      track.index = address(track.index, folder)
    end
  end
  count = count + 1
  local id = "genie-" .. count
  -- Text such as "</script>" in the JSON can end the script element early, so the JSON writes
  -- each "<" as "\u003c". The character "<" can occur only in JSON strings.
  local json = pandoc.json.encode(options):gsub("<", "\\u003c")
  return pandoc.RawBlock(
    "html",
    '<div class="genie-figure" id="' .. id .. '"></div>\n'
      .. '<script type="application/json" data-genie="' .. id .. '">' .. json .. "</script>"
  )
end

-- The PNG image for other formats. genie-cli draws it in the folder genie-images beside the
-- document. The name of the image comes from the path of the JSON file, so two JSON files with
-- the same name in different folders give different images. An example is example-brca1.png
-- for example/brca1.json.
local function image(name, file, folder)
  local images = pandoc.path.join({ folder, "genie-images" })
  pandoc.system.make_directory(images, true)
  local stem = pandoc.path.split_extension(name):gsub("[/\\:]", "-")
  local output = pandoc.path.join({ images, stem .. ".png" })
  local ok, problem = pcall(pandoc.pipe, "genie-cli", { "image", file, output }, "")
  if not ok then
    stop("genie-cli cannot draw the image of " .. name .. ". " .. tostring(problem))
  end
  return pandoc.Para({ pandoc.Image({}, "genie-images/" .. stem .. ".png") })
end

return {
  ["genie"] = function(args)
    local name = pandoc.utils.stringify(args[1] or "")
    if name == "" then
      stop("The genie shortcode needs a JSON file of options, as in {{< genie brca1.json >}}.")
    end
    local folder = pandoc.path.directory(quarto.doc.input_file)
    local file = pandoc.path.join({ folder, name })
    if quarto.doc.is_format("html:js") then
      return viewer(file, pandoc.path.directory(name))
    end
    return image(name, file, folder)
  end,
}

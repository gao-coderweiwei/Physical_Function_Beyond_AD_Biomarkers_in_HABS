palette_new <- c(
  dark = "#111111",
  neutral = "#B8B4BD",
  neutral_dark = "#6E6A73",
  neutral_light = "#ECEAEE",
  teal = "#4B9692",
  teal_dark = "#2E7775",
  orange = "#D79B62",
  rose = "#C97886",
  blue = "#7894C8",
  green = "#84AD7D",
  purple = "#9A86B5",
  gold = "#C6A55D",
  navy = "#52758F",
  coral = "#C66F61",
  pale_teal = "#E5F0EE",
  pale_orange = "#F5ECE1",
  pale_blue = "#E8EDF6",
  pale_rose = "#F5E8EB"
)

model_palette <- c(
  "Clinical" = palette_new[["orange"]],
  "Core multimodal" = palette_new[["teal"]]
)

speed_palette <- c(
  "Standard" = palette_new[["teal"]],
  "+ Trails A" = palette_new[["orange"]],
  "+ Trails A + Digit" = palette_new[["purple"]]
)

race_palette <- c(
  "Hispanic-MA" = palette_new[["rose"]],
  "NHB" = palette_new[["blue"]],
  "NHW" = palette_new[["green"]]
)

biomarker_palette <- c(
  "Plasma p-tau217" = palette_new[["rose"]],
  "Plasma GFAP" = palette_new[["gold"]],
  "Tau PET" = palette_new[["purple"]],
  "Amyloid PET" = palette_new[["blue"]],
  "Cortical thickness" = palette_new[["green"]],
  "Hippocampal volume" = palette_new[["teal"]]
)

cognition_palette <- c(
  "MemExec" = palette_new[["teal"]],
  "Exec-speed" = palette_new[["orange"]],
  "Digit Symbol" = palette_new[["blue"]],
  "Trails B" = palette_new[["purple"]]
)

at_palette <- c(
  "A-/T-" = palette_new[["green"]],
  "A-/T+" = palette_new[["gold"]],
  "A+/T-" = palette_new[["blue"]],
  "A+/T+" = palette_new[["rose"]]
)

interaction_palette <- c(
  "CDR Global" = palette_new[["navy"]],
  "CDR-SB" = palette_new[["coral"]],
  "Digit Symbol" = palette_new[["gold"]],
  "Exec-speed" = palette_new[["blue"]],
  "MemExec" = palette_new[["teal"]],
  "Trails B" = palette_new[["purple"]]
)

import type { InventoryMaterialUnitSummary, InventoryStockListItem } from '~/types/inventory'

export type MaterialStockEntriesSummary = {
  // The stock entries to show, newest first.
  entries: InventoryStockListItem[]
  // Sum of the shown entries in the base unit of the material, e.g. '900'.
  totalInBaseUnits: string
  // The unit all shown entries are counted in. `null` when they use different units,
  // or when that unit is the base unit (the base unit total already says it).
  sharedStockUnit: InventoryMaterialUnitSummary | null
  // Sum of the shown entries in `sharedStockUnit`, e.g. '9'. `null` when `sharedStockUnit` is `null`.
  totalInSharedStockUnit: string | null
}

// The API sends quantities with 6 decimal places, e.g. '400.000000'.
const MILLIONTHS_PER_UNIT = 1_000_000

/**
 * Turns an API decimal string into a whole number of millionths.
 * Adding whole numbers is exact, while adding decimals is not (0.1 + 0.2 = 0.30000000000000004).
 *
 * Accepted data examples:
 * - `'400.000000'`
 * - `'0.100000'`
 * - `'abc'`
 *
 * Returned data examples:
 * - `400000000`
 * - `100000`
 * - `0` (text that is not a number counts as nothing)
 */
const toMillionths = (value: string): number => {
  const numberValue = Number(value)
  if (value.trim() === '' || Number.isNaN(numberValue)) {
    return 0
  }

  return Math.round(numberValue * MILLIONTHS_PER_UNIT)
}

/**
 * Turns a whole number of millionths back into a short number text.
 *
 * Accepted data examples:
 * - `900000000`
 * - `300000`
 *
 * Returned data examples:
 * - `'900'`
 * - `'0.3'`
 */
const formatMillionths = (millionths: number): string => {
  return String(millionths / MILLIONTHS_PER_UNIT)
}

/**
 * Says whether `entry` was created later than `otherEntry`.
 * Entries created at the same moment (an import) are told apart by the larger id.
 */
const isNewerEntry = (entry: InventoryStockListItem, otherEntry: InventoryStockListItem): boolean => {
  const entryTime = new Date(entry.created_at).getTime()
  const otherEntryTime = new Date(otherEntry.created_at).getTime()
  if (entryTime !== otherEntryTime) {
    return entryTime > otherEntryTime
  }

  return entry.id > otherEntry.id
}

const sortNewestFirst = (entries: InventoryStockListItem[]): InventoryStockListItem[] => {
  return [...entries].sort((firstEntry, secondEntry) => {
    return isNewerEntry(firstEntry, secondEntry) ? -1 : 1
  })
}

/**
 * Picks the stock entries of one material that the details panel shows:
 * all entries with a quantity above 0, or, when there is none, only the newest empty entry.
 * Archived entries are left out.
 *
 * Accepted data example:
 * - `[{ id: 1259, quantity: '400.000000', ... }, { id: 1299, quantity: '500.000000', ... }, { id: 1051, quantity: '0.000000', ... }]`
 *
 * Returned data examples:
 * - `[{ id: 1299, ... }, { id: 1259, ... }]` (newest first, the empty entry is left out)
 * - `[{ id: 1052, quantity: '0.000000', ... }]` when all entries are empty
 * - `[]` when the material has no entries
 */
export const selectMaterialStockEntries = (entries: InventoryStockListItem[]): InventoryStockListItem[] => {
  const activeEntries = entries.filter((entry) => !entry.is_archived)
  const sortedEntries = sortNewestFirst(activeEntries)
  const filledEntries = sortedEntries.filter((entry) => toMillionths(entry.quantity) > 0)

  if (filledEntries.length > 0) {
    return filledEntries
  }

  // No entry has anything left: the newest one still tells where the material was and how it was ordered.
  return sortedEntries.slice(0, 1)
}

/**
 * Finds the unit that all given entries are counted in.
 * Returns `null` when there are no entries, when they use different units,
 * or when the common unit is the base unit.
 */
const findSharedStockUnit = (entries: InventoryStockListItem[]): InventoryMaterialUnitSummary | null => {
  const firstEntry = entries[0]
  if (!firstEntry) {
    return null
  }

  const firstUnit = firstEntry.stock_unit
  if (firstUnit.is_base_unit) {
    return null
  }

  for (const entry of entries) {
    if (entry.stock_unit.id !== firstUnit.id) {
      return null
    }
  }

  return firstUnit
}

/**
 * Builds what the "stock entries of this material" block shows: the entries and their total.
 * Entries of one material can be counted in different units (box, carton), so the total
 * is added up in base units, which the API sends for every entry.
 *
 * Accepted data example:
 * - `[{ id: 1259, quantity: '400.000000', quantity_in_base_units: '400.000000', ... }, { id: 1299, quantity: '500.000000', quantity_in_base_units: '500.000000', ... }, { id: 1051, quantity: '0.000000', ... }]`
 *
 * Returned data examples:
 * - `{ entries: [{ id: 1299, ... }, { id: 1259, ... }], totalInBaseUnits: '900', sharedStockUnit: null, totalInSharedStockUnit: null }`
 * - two entries of 4 and 5 cartons of 100: `{ entries: [...], totalInBaseUnits: '900', sharedStockUnit: { display_name: '[carton]', ... }, totalInSharedStockUnit: '9' }`
 */
export const buildMaterialStockEntriesSummary = (entries: InventoryStockListItem[]): MaterialStockEntriesSummary => {
  const shownEntries = selectMaterialStockEntries(entries)

  let baseUnitMillionths = 0
  let stockUnitMillionths = 0
  for (const entry of shownEntries) {
    baseUnitMillionths += toMillionths(entry.quantity_in_base_units)
    stockUnitMillionths += toMillionths(entry.quantity)
  }

  const sharedStockUnit = findSharedStockUnit(shownEntries)

  return {
    entries: shownEntries,
    totalInBaseUnits: formatMillionths(baseUnitMillionths),
    sharedStockUnit,
    totalInSharedStockUnit: sharedStockUnit === null ? null : formatMillionths(stockUnitMillionths),
  }
}

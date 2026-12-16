import type { AdjustInventoryStockQuantityPayload, InventoryStockAdjustmentDirection } from '~/types/inventory'

/**
 * What the user typed into the "add / remove" form of "Adjust stock".
 *
 * Example: `{ direction: 'add', quantityText: '2', unitIdText: '7' }`
 */
export type StockQuantityChangeDraft = {
  direction: InventoryStockAdjustmentDirection
  quantityText: string
  unitIdText: string
}

export type StockQuantityChangeProblem = 'unit_required' | 'quantity_invalid'

/**
 * Either the request body or the reason the form cannot be sent.
 *
 * Example: `{ payload: { direction: 'add', quantity: '2', unit_id: 7 }, problem: null }`
 * Example: `{ payload: null, problem: 'quantity_invalid' }`
 */
export type StockQuantityChangeResult =
  | { payload: AdjustInventoryStockQuantityPayload; problem: null }
  | { payload: null; problem: StockQuantityChangeProblem }

// The server stores quantities with at most six decimal places.
const QUANTITY_PATTERN = /^\d+(\.\d{1,6})?$/

/**
 * Checks the form and builds the request body.
 *
 * The quantity is sent as text, exactly as typed: the conversion into the
 * stock unit is done on the server with exact decimals, never here.
 */
export const buildStockQuantityChangePayload = (draft: StockQuantityChangeDraft): StockQuantityChangeResult => {
  const unitId = Number.parseInt(draft.unitIdText.trim(), 10)
  if (!Number.isInteger(unitId) || unitId <= 0) {
    return { payload: null, problem: 'unit_required' }
  }

  // A comma is refused on purpose: "1,000" could mean one thousand or one,
  // and a wrong guess would silently change the stock by the wrong amount.
  const quantity = draft.quantityText.trim()
  if (!QUANTITY_PATTERN.test(quantity) || Number.parseFloat(quantity) <= 0) {
    return { payload: null, problem: 'quantity_invalid' }
  }

  return {
    payload: { direction: draft.direction, quantity, unit_id: unitId },
    problem: null,
  }
}

import type { CreateInventoryMaterialPayload } from '~/types/inventory'

/**
 * What the user fills in to create a new material from the add-item window.
 *
 * Example:
 * - `{ name: 'Filter tips 200ul', unitId: '5', storageTemperature: '' }`
 */
export type NewMaterialDraft = {
  name: string
  // Id of the unit of measure as text, e.g. '5'. '' = not chosen yet.
  unitId: string
  // Only used for reagents, e.g. '4°C'. '' = not chosen yet.
  storageTemperature: string
}

export const buildEmptyNewMaterialDraft = (): NewMaterialDraft => ({
  name: '',
  unitId: '',
  storageTemperature: '',
})

/**
 * The backend requires a storage temperature for these item types, so the
 * names here must stay the same as in the material serializer of the API.
 *
 * Examples:
 * - `'Reagent'` -> `true`
 * - `'tip box'` -> `false`
 */
export const isReagentItemTypeName = (itemTypeName: string): boolean => {
  const normalizedName = itemTypeName.trim().toLowerCase()
  return normalizedName === 'reagent' || normalizedName === 'reagents'
}

const parseUnitId = (unitIdText: string): number | null => {
  const unitId = Number.parseInt(unitIdText, 10)
  return Number.isInteger(unitId) && unitId > 0 ? unitId : null
}

/**
 * Lists what is still missing before the new material can be created.
 *
 * Returned data examples:
 * - `[]` when everything is filled in
 * - `['Name is required.', 'Unit is required.']`
 */
export const getNewMaterialValidationMessages = (draft: NewMaterialDraft, isReagent: boolean): string[] => {
  const messages: string[] = []

  if (draft.name.trim() === '') {
    messages.push('Name is required.')
  }
  if (parseUnitId(draft.unitId) === null) {
    messages.push('Unit is required.')
  }
  if (isReagent && draft.storageTemperature.trim() === '') {
    messages.push('Storage temperature is required for reagents.')
  }

  return messages
}

/**
 * Builds the request that creates the material together with its first unit.
 *
 * Accepted data example:
 * - `({ name: ' Filter tips 200ul ', unitId: '5', storageTemperature: '' }, 3, false)`
 *
 * Returned data examples:
 * - `{ product_name: 'Filter tips 200ul', item_type_id: 3, initial_unit_id: 5 }`
 * - `{ product_name: 'Ethanol', item_type_id: 9, initial_unit_id: 2, storage_temperature: 'RT' }` for a reagent
 * - `null` when something required is missing
 */
export const buildNewMaterialPayload = (
  draft: NewMaterialDraft,
  itemTypeId: number,
  isReagent: boolean,
): CreateInventoryMaterialPayload | null => {
  if (itemTypeId <= 0) {
    return null
  }
  if (getNewMaterialValidationMessages(draft, isReagent).length > 0) {
    return null
  }

  const unitId = parseUnitId(draft.unitId)
  if (unitId === null) {
    return null
  }

  const payload: CreateInventoryMaterialPayload = {
    product_name: draft.name.trim(),
    item_type_id: itemTypeId,
    initial_unit_id: unitId,
  }

  if (isReagent) {
    payload.storage_temperature = draft.storageTemperature.trim()
  }

  return payload
}
